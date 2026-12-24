/*--------------------------------------------------------------------------*/
/*---------------------------- File diverse.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the sample states of
 * the cost partitionings [see CostPartitioning.h]: random-walk, the random
 * walks of random_walk_state() on a chain, whose last state is the length,
 * and on the 8-puzzle; patterns, the interesting patterns of a
 * small factored task and, against a reference written here, of the SAS+
 * tasks of the data, read as factored domains; cond-projection, the
 * projections of a small task with conditional effects and of random ones
 * against a reference written here, with their saturated cost
 * partitionings against h*; diverse-orders, the orders
 * of hill_climb_order() and diversify() on the 8-puzzle, on the 15-puzzle
 * and on small abstractions of Rubik's cube; cp-store, the tables shared
 * by CostPartitionStore and its values cut above a bound.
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

#include "PBeFS/astar/RubiksCube.h"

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

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
using Tile8 = TileAbstraction< 3 , 3 >;
using Tile15 = TileAbstraction< 4 , 4 >;
using Cube = RubiksCube::state_type;
using CubeAbstraction = ExplicitAbstraction< Cube >;

// the value of the saturated cost partitioning of order at the abstract
// states at, by saturated_partition()
template< class S >
double scp_value( std::span< const S > s ,
                  const std::vector< std::uint32_t > & order ,
                  std::span< const std::uint64_t > at ,
                  std::span< const std::int64_t > cost )
{
 return( CostPartitionStore< int >::order_value(
          saturated_partition( s , std::span< const std::uint32_t >( order ) ,
                               cost ) , 1 , at ) );
 }

// true if the stores a and b hold the same tables
template< class State >
bool same_tables( const CostPartitionStore< State > & a ,
                  const CostPartitionStore< State > & b )
{
 bool same = a.num_orders() == b.num_orders();
 for( std::size_t k = 0 ; same && ( k < a.num_orders() ) ; ++k )
  for( std::size_t i = 0 ; same && ( i < a.num_abstractions() ) ; ++i )
   same = std::ranges::equal( a.table( k , i ) , b.table( k , i ) );
 return( same );
 }

// the bytes of the tables of a store, each table of each order counted
template< class State >
std::size_t table_bytes( const CostPartitionStore< State > & a )
{
 std::size_t b = 0;
 for( std::size_t k = 0 ; k < a.num_orders() ; ++k )
  for( std::size_t i = 0 ; i < a.num_abstractions() ; ++i )
   b += a.table( k , i ).size() * sizeof( std::int32_t );
 return( b );
 }

// the abstraction of the cube of n abstract states, map the image of a
// cube and rep a cube of the abstract state a (none if it has none): the
// moves of the representatives, the image of the solved cube the goal
template< class Map , class Rep >
CubeAbstraction cube_abstraction( std::uint32_t n , Map map , Rep rep )
{
 std::vector< CubeAbstraction::Transition > tr;
 for( std::uint32_t a = 0 ; a < n ; ++a ) {
  const std::optional< Cube > c = rep( a );
  if( c )
   for( int m = 0 ; m < RubiksCube::moves ; ++m )
    tr.push_back( { a , std::uint32_t( m ) ,
                    std::uint32_t( map( RubiksCube::apply( *c , m ) ) ) } );
  }
 const std::uint32_t goal = std::uint32_t( map( RubiksCube::solved() ) );
 return( CubeAbstraction( n , { goal } , tr , RubiksCube::moves , {} ,
                          map ) );
 }

// three abstractions of the cube: the orientations of the corners, those
// of the edges, and the places and orientations of the corners 0 and 1
std::vector< CubeAbstraction > cube_abstractions( void )
{
 std::vector< CubeAbstraction > v;
 v.push_back( cube_abstraction( 2187 , []( const Cube & s ) {
  std::uint64_t a = 0;
  for( int i = 6 ; i >= 0 ; --i )
   a = 3 * a + s[ std::size_t( i ) ] % 3;
  return( a );
  } , []( std::uint32_t a ) {
  Cube c = RubiksCube::solved();
  int sum = 0;
  for( int i = 0 ; i < 7 ; ++i , a /= 3 ) {
   c[ std::size_t( i ) ] = std::uint8_t( 3 * i + int( a % 3 ) );
   sum += int( a % 3 );
   }
  c[ 7 ] = std::uint8_t( 21 + ( 3 - sum % 3 ) % 3 );
  return( std::optional< Cube >( c ) );
  } ) );
 v.push_back( cube_abstraction( 2048 , []( const Cube & s ) {
  std::uint64_t a = 0;
  for( int i = 10 ; i >= 0 ; --i )
   a = 2 * a + s[ std::size_t( 8 + i ) ] % 2;
  return( a );
  } , []( std::uint32_t a ) {
  Cube c = RubiksCube::solved();
  int sum = 0;
  for( int i = 0 ; i < 11 ; ++i , a /= 2 ) {
   c[ std::size_t( 8 + i ) ] = std::uint8_t( 2 * i + int( a % 2 ) );
   sum += int( a % 2 );
   }
  c[ 19 ] = std::uint8_t( 22 + sum % 2 );
  return( std::optional< Cube >( c ) );
  } ) );
 v.push_back( cube_abstraction( 576 , []( const Cube & s ) {
  std::uint64_t p[ 2 ] = { 0 , 0 };
  for( std::size_t i = 0 ; i < 8 ; ++i )
   if( s[ i ] / 3 < 2 )
    p[ s[ i ] / 3 ] = 3 * i + s[ i ] % 3;
  return( 24 * p[ 0 ] + p[ 1 ] );
  } , []( std::uint32_t a ) {
  const std::uint32_t p0 = a / 24 / 3 , p1 = a % 24 / 3;
  if( p0 == p1 )
   return( std::optional< Cube >() );
  Cube c = RubiksCube::solved();
  std::uint8_t next = 2;
  for( std::uint32_t i = 0 ; i < 8 ; ++i )
   c[ i ] = i == p0 ? std::uint8_t( a / 24 % 3 )
            : i == p1 ? std::uint8_t( 3 + a % 3 )
            : std::uint8_t( 3 * next++ );
  return( std::optional< Cube >( c ) );
  } ) );
 return( v );
 }

// the distance from the solved cube of each cube at most depth moves away,
// by a breadth-first search (the moves are reversible)
std::map< Cube , int > cube_ball( int depth )
{
 std::map< Cube , int > dist{ { RubiksCube::solved() , 0 } };
 std::vector< Cube > level{ RubiksCube::solved() };
 for( int d = 1 ; d <= depth ; ++d ) {
  std::vector< Cube > next;
  for( const Cube & s : level )
   for( int m = 0 ; m < RubiksCube::moves ; ++m ) {
    const Cube t = RubiksCube::apply( s , m );
    if( dist.emplace( t , d ).second )
     next.push_back( t );
    }
  level = std::move( next );
  }
 return( dist );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// a factored task with conditional effects: the lists of ListTask, the
// conditional effects of each operator, after its effects, and the costs
struct CondTask {
 using state_type = Values;
 using cost_type = int;
 struct Effect {
  std::uint32_t var , value;
  std::vector< FactoredFact > cond;
  };
 struct Op {
  std::vector< FactoredFact > pre , eff;
  std::vector< Effect > cond;
  int cost = 1;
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
 int operator_cost( std::uint32_t o ) const { return( ops[ o ].cost ); }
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
 bool has_conditional_effects( void ) const {
  return( std::ranges::any_of( ops , []( const Op & o ) {
           return( ! o.cond.empty() );
           } ) );
  }
 template< class F >
 void for_each_conditional_effect( std::uint32_t o , F && f ) const {
  for( const auto & e : ops[ o ].cond )
   f( e.var , e.value , std::span< const FactoredFact >( e.cond ) );
  }

 // the successor of s by o, none if o is not applicable: the conditions
 // read in s, the last effect that holds on a variable counting
 std::optional< Values > apply( std::uint32_t o , const Values & s ) const {
  const auto holds = [ & ]( const std::vector< FactoredFact > & p ) {
   return( std::ranges::all_of( p , [ & ]( const FactoredFact & f ) {
            return( s[ f.var ] == f.value );
            } ) );
   };
  if( ! holds( ops[ o ].pre ) )
   return( std::nullopt );
  Values t = s;
  for( const auto & e : ops[ o ].eff )
   t[ e.var ] = e.value;
  for( const auto & e : ops[ o ].cond )
   if( holds( e.cond ) )
    t[ e.var ] = e.value;
  return( t );
  }

 // the states of the task, by their number in mixed radix
 std::size_t num_states( void ) const {
  std::size_t n = 1;
  for( auto r : ranges )
   n *= r;
  return( n );
  }
 Values state( std::size_t i ) const {
  Values s( ranges.size() );
  for( std::size_t v = 0 ; v < ranges.size() ; ++v ) {
   s[ v ] = std::uint32_t( i % ranges[ v ] );
   i /= ranges[ v ];
   }
  return( s );
  }
 std::size_t index( const Values & s ) const {
  std::size_t i = 0 , m = 1;
  for( std::size_t v = 0 ; v < ranges.size() ; ++v ) {
   i += s[ v ] * m;
   m *= ranges[ v ];
   }
  return( i );
  }
 };

static_assert( ConditionalFactoredDomain< CondTask > );

// the distances to the goals of the graph of n states whose arcs are
// ( a , cost , b ), by Bellman and Ford; cp_infinity where no goal is
// reached
std::vector< std::int64_t > reference_distances(
 std::size_t n , const std::vector< char > & goal ,
 const std::vector< std::tuple< std::size_t , int , std::size_t > > & arcs )
{
 std::vector< std::int64_t > h( n , cp_infinity );
 for( std::size_t a = 0 ; a < n ; ++a )
  if( goal[ a ] )
   h[ a ] = 0;
 for( bool changed = true ; changed ; ) {
  changed = false;
  for( const auto & [ a , c , b ] : arcs )
   if( ( h[ b ] < cp_infinity ) && ( h[ b ] + c < h[ a ] ) ) {
    h[ a ] = h[ b ] + c;
    changed = true;
    }
  }
 return( h );
 }

// h* of every state of d, by the moves of apply()
std::vector< std::int64_t > reference_hstar( const CondTask & d )
{
 const std::size_t n = d.num_states();
 std::vector< char > goal( n , 0 );
 std::vector< std::tuple< std::size_t , int , std::size_t > > arcs;
 for( std::size_t i = 0 ; i < n ; ++i ) {
  const Values s = d.state( i );
  goal[ i ] = std::ranges::all_of( d.goal , [ & ]( const FactoredFact & f ) {
               return( s[ f.var ] == f.value );
               } );
  for( std::uint32_t o = 0 ; o < d.ops.size() ; ++o )
   if( const auto t = d.apply( o , s ) )
    arcs.emplace_back( i , d.ops[ o ].cost , d.index( *t ) );
  }
 return( reference_distances( n , goal , arcs ) );
 }

// the transitions ( a , o , b ) of the projection of d on p, written apart
// from the library: at the values y of p, each effect on p holds, fails or
// is undecided by y and pre( o ), and every choice of the undecided ones
// is applied, the effects in their order
std::set< std::tuple< std::uint64_t , std::uint32_t , std::uint64_t > >
reference_projection( const CondTask & d , const Values & p )
{
 std::vector< std::uint64_t > mult( p.size() );
 std::uint64_t n = 1;
 for( std::size_t j = 0 ; j < p.size() ; ++j ) {
  mult[ j ] = n;
  n *= d.ranges[ p[ j ] ];
  }
 const auto pos = [ & ]( std::uint32_t v ) {
  const auto it = std::ranges::find( p , v );
  return( it == p.end() ? -1 : int( it - p.begin() ) );
  };
 std::set< std::tuple< std::uint64_t , std::uint32_t , std::uint64_t > > tr;
 for( std::uint64_t a = 0 ; a < n ; ++a ) {
  Values y( p.size() );
  for( std::size_t j = 0 ; j < p.size() ; ++j )
   y[ j ] = std::uint32_t( ( a / mult[ j ] ) % d.ranges[ p[ j ] ] );
  for( std::uint32_t o = 0 ; o < d.ops.size() ; ++o ) {
   const auto & op = d.ops[ o ];
   const auto in_pre = [ & ]( std::uint32_t v ) -> std::int64_t {
    for( const auto & f : op.pre )
     if( f.var == v )
      return( f.value );
    return( -1 );
    };
   bool ok = true;
   for( const auto & f : op.pre )
    if( ( pos( f.var ) >= 0 ) && ( y[ std::size_t( pos( f.var ) ) ] !=
                                   f.value ) )
     ok = false;
   if( ! ok )
    continue;
   // the effects on p: position, value, 1 if sure, 2 if undecided
   std::vector< std::tuple< int , std::uint32_t , int > > e;
   for( const auto & f : op.eff )
    if( pos( f.var ) >= 0 )
     e.emplace_back( pos( f.var ) , f.value , 1 );
   for( const auto & c : op.cond ) {
    if( pos( c.var ) < 0 )
     continue;
    int status = 1;
    for( const auto & f : c.cond )
     if( pos( f.var ) >= 0 ) {
      if( y[ std::size_t( pos( f.var ) ) ] != f.value )
       status = 0;
      }
     else
      if( in_pre( f.var ) >= 0 ) {
       if( in_pre( f.var ) != std::int64_t( f.value ) )
        status = 0;
       }
      else
       if( status == 1 )
        status = 2;
    if( status > 0 )
     e.emplace_back( pos( c.var ) , c.value , status );
    }
   if( e.empty() )
    continue;
   std::vector< std::size_t > open;
   for( std::size_t i = 0 ; i < e.size() ; ++i )
    if( std::get< 2 >( e[ i ] ) == 2 )
     open.push_back( i );
   for( std::uint64_t m = 0 ; m < ( std::uint64_t( 1 ) << open.size() ) ;
        ++m ) {
    Values z = y;
    for( std::size_t i = 0 , k = 0 ; i < e.size() ; ++i ) {
     bool fires = std::get< 2 >( e[ i ] ) == 1;
     if( ( k < open.size() ) && ( open[ k ] == i ) )
      fires = ( m >> k++ ) & 1;
     if( fires )
      z[ std::size_t( std::get< 0 >( e[ i ] ) ) ] = std::get< 1 >( e[ i ] );
     }
    std::uint64_t b = 0;
    for( std::size_t j = 0 ; j < p.size() ; ++j )
     b += z[ j ] * mult[ j ];
    tr.emplace( a , o , b );
    }
   }
  }
 return( tr );
 }

// the transitions ( a , o , b ) of x, the self-loops left out
template< class X >
std::set< std::tuple< std::uint64_t , std::uint32_t , std::uint64_t > >
moves_of( const X & x )
{
 std::set< std::tuple< std::uint64_t , std::uint32_t , std::uint64_t > > tr;
 for( std::uint64_t b = 0 ; b < x.size() ; ++b )
  x.for_each_labelled_predecessor( b , [ & ]( std::uint64_t a ,
                                              std::uint32_t l ) {
   if( a != b )
    tr.emplace( a , l , b );
   } );
 return( tr );
 }

// a random task of 2 to 4 variables of 2 or 3 values, with 3 to 6
// operators of costs 0 to 3, each with some preconditions, effects and
// up to 3 conditional effects of up to 2 facts, and a goal of 1 or 2 facts
CondTask random_cond_task( std::mt19937_64 & g )
{
 const auto u = [ & ]( std::uint32_t lo , std::uint32_t hi ) {
  return( std::uint32_t( std::uniform_int_distribution< std::uint32_t >(
                          lo , hi )( g ) ) );
  };
 CondTask d;
 const std::uint32_t nv = u( 2 , 4 );
 for( std::uint32_t v = 0 ; v < nv ; ++v )
  d.ranges.push_back( u( 2 , 3 ) );
 const auto fact = [ & ]( std::uint32_t v ) {
  return( FactoredFact{ v , u( 0 , d.ranges[ v ] - 1 ) } );
  };
 const std::uint32_t no = u( 3 , 6 );
 for( std::uint32_t o = 0 ; o < no ; ++o ) {
  CondTask::Op op;
  op.cost = int( u( 0 , 3 ) );
  for( std::uint32_t v = 0 ; v < nv ; ++v ) {
   if( u( 0 , 2 ) == 0 )
    op.pre.push_back( fact( v ) );
   if( u( 0 , 2 ) == 0 )
    op.eff.push_back( fact( v ) );
   }
  for( std::uint32_t e = u( 0 , 3 ) ; e > 0 ; --e ) {
   CondTask::Effect c{ 0 , 0 , {} };
   const FactoredFact f = fact( u( 0 , nv - 1 ) );
   c.var = f.var;
   c.value = f.value;
   for( std::uint32_t k = u( 0 , 2 ) ; k > 0 ; --k )
    c.cond.push_back( fact( u( 0 , nv - 1 ) ) );
   op.cond.push_back( std::move( c ) );
   }
  d.ops.push_back( std::move( op ) );
  }
 const std::uint32_t g0 = u( 0 , nv - 1 );
 d.goal.push_back( fact( g0 ) );
 if( u( 0 , 1 ) == 1 )
  d.goal.push_back( fact( ( g0 + 1 ) % nv ) );
 d.init = d.state( 0 );
 return( d );
 }

// the projections of d on every nonempty set of its variables against the
// reference, the moves of d among their transitions, and the saturated
// cost partitionings of the identity order and of 3 random ones admissible
// and consistent on every state: false at the first failure, which what
// names
bool check_cond_task( const CondTask & d , std::uint64_t seed ,
                      std::string & what )
{
 using Space = ExplicitAbstraction< Values >;
 const std::size_t nv = d.num_variables() , n = d.num_states();
 std::vector< std::int64_t > cost;
 for( const auto & op : d.ops )
  cost.push_back( op.cost );
 const std::span< const std::int64_t > c( cost );
 std::vector< Space > spaces;
 for( std::uint32_t m = 1 ; m < ( 1u << nv ) ; ++m ) {
  Values p;
  for( std::uint32_t v = 0 ; v < nv ; ++v )
   if( ( m >> v ) & 1 )
    p.push_back( v );
  const Space x = projection( d , p );
  const auto ref = reference_projection( d , p );
  std::set< std::tuple< std::uint64_t , std::uint32_t , std::uint64_t > >
   loopless;
  std::vector< std::tuple< std::size_t , int , std::size_t > > arcs;
  for( const auto & [ a , o , b ] : ref ) {
   if( a != b )
    loopless.emplace( a , o , b );
   arcs.emplace_back( a , d.ops[ o ].cost , b );
   }
  if( moves_of( x ) != loopless ) {
   what = "the transitions";
   return( false );
   }
  std::vector< char > goal( x.size() , 0 );
  x.for_each_goal( [ & ]( std::uint64_t a ) { goal[ a ] = 1; } );
  if( goal_distances( x , c ) !=
      reference_distances( x.size() , goal , arcs ) ) {
   what = "the distances";
   return( false );
   }
  for( std::size_t i = 0 ; i < n ; ++i ) {
   const Values s = d.state( i );
   for( std::uint32_t o = 0 ; o < d.ops.size() ; ++o )
    if( const auto t = d.apply( o , s ) ) {
     const std::uint64_t a = x.abstract_state( s ) ,
                         b = x.abstract_state( *t );
     if( ( a != b ) && ! loopless.contains( { a , o , b } ) ) {
      what = "a move of the task";
      return( false );
      }
     }
   }
  spaces.push_back( x );
  }
 const auto hstar = reference_hstar( d );
 std::vector< std::vector< std::uint32_t > > orders( 1 ,
  std::vector< std::uint32_t >( spaces.size() ) );
 std::iota( orders[ 0 ].begin() , orders[ 0 ].end() , 0u );
 for( std::uint64_t k = 1 ; k <= 3 ; ++k )
  orders.push_back( random_order( spaces.size() , seed + k ) );
 for( const auto & order : orders ) {
  const auto tables = saturated_partition(
   std::span< const Space >( spaces ) ,
   std::span< const std::uint32_t >( order ) , c );
  std::vector< std::int64_t > h( n , 0 );
  for( std::size_t i = 0 ; i < n ; ++i ) {
   const Values s = d.state( i );
   for( std::size_t j = 0 ; j < spaces.size() ; ++j ) {
    const std::int32_t x = tables[ j ][ spaces[ j ].abstract_state( s ) ];
    h[ i ] = ( ( h[ i ] >= cp_infinity ) || ( x == cp_dead_end ) )
              ? cp_infinity : h[ i ] + x;
    }
   if( ( hstar[ i ] < cp_infinity ) && ! ( h[ i ] <= hstar[ i ] ) ) {
    what = "admissibility";
    return( false );
    }
   }
  for( std::size_t i = 0 ; i < n ; ++i )
   for( std::uint32_t o = 0 ; o < d.ops.size() ; ++o )
    if( const auto t = d.apply( o , d.state( i ) ) ) {
     const std::size_t j = d.index( *t );
     if( ( hstar[ j ] < cp_infinity ) &&
         ! ( h[ i ] <= d.ops[ o ].cost + h[ j ] ) ) {
      what = "consistency";
      return( false );
      }
     }
  }
 return( true );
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

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the projections of conditional effects: on a task of a position (0, 3
// places) and 3 lamps (1, 2 and 3, all to be lit), with the moves of cost
// 1, an operator of cost 2 that lights the lamp of the position, one of
// cost 1 that swaps the lamps 1 and 2, and one of cost 1 at the place 2
// that copies the lamp 1 into the lamp 3 (an effect and a conditional one
// on it, the last counting), h* = 7 by hand; the transitions of a decided
// effect and of two undecided ones; the causal graph with the arcs of the
// conditions, and the interesting patterns that they give; every
// projection against a reference written apart, the moves among its
// transitions and the saturated cost partitionings admissible and
// consistent, on this task and on 300 random ones

void test_cond_projection( const std::string & )
{
 using Space = ExplicitAbstraction< Values >;
 using Pair = std::pair< std::uint64_t , std::uint64_t >;
 CondTask d;
 d.ranges = { 3 , 2 , 2 , 2 };
 d.init = { 0 , 0 , 0 , 0 };
 d.goal = { { 1 , 1 } , { 2 , 1 } , { 3 , 1 } };
 for( std::uint32_t a = 0 ; a < 3 ; ++a )
  for( std::uint32_t b = 0 ; b < 3 ; ++b )
   if( ( a + 1 == b ) || ( b + 1 == a ) )
    d.ops.push_back( { { { 0 , a } } , { { 0 , b } } , {} , 1 } );
 CondTask::Op press{ {} , {} , {} , 2 } , swap{ {} , {} , {} , 1 };
 for( std::uint32_t i = 0 ; i < 3 ; ++i )
  press.cond.push_back( { 1 + i , 1 , { { 0 , i } } } );
 for( std::uint32_t x = 0 ; x < 2 ; ++x ) {
  swap.cond.push_back( { 2 , x , { { 1 , x } } } );
  swap.cond.push_back( { 1 , x , { { 2 , x } } } );
  }
 d.ops.push_back( press );                                     // 4
 d.ops.push_back( swap );                                      // 5
 d.ops.push_back( { { { 0 , 2 } } , { { 3 , 0 } } ,
                    { { 3 , 1 , { { 1 , 1 } } } } , 1 } );    // 6
 const auto hstar = reference_hstar( d );
 check( d.has_conditional_effects() && has_conditional_effects( d ) &&
        ( hstar[ d.index( d.init ) ] == 7 ) ,
        "the lamps: conditional effects, h* = 7" );
 const auto label = [ & ]( const Space & x , std::uint32_t l ) {
  std::set< Pair > t;
  for( std::uint64_t b = 0 ; b < x.size() ; ++b )
   x.for_each_labelled_predecessor( b , [ & ]( std::uint64_t a ,
                                               std::uint32_t m ) {
    if( m == l )
     t.emplace( a , b );
    } );
  return( t );
  };
 const Space p13 = projection( d , { 1 , 3 } ) , p2 = projection( d , { 2 } );
 check( label( p13 , 6 ) == std::set< Pair >{ { 0 , 0 } , { 1 , 3 } ,
                                              { 2 , 0 } , { 3 , 3 } } ,
        "projection on the lamps 1 and 3: the copy decided, the last "
        "effect counting" );
 const std::vector< std::int64_t > cost{ 1 , 1 , 1 , 1 , 2 , 1 , 1 };
 check( ( label( p2 , 5 ) == std::set< Pair >{ { 0 , 0 } , { 0 , 1 } ,
                                               { 1 , 0 } , { 1 , 1 } } ) &&
        ( label( p2 , 4 ) == std::set< Pair >{ { 0 , 0 } , { 0 , 1 } ,
                                               { 1 , 1 } } ) &&
        p2.is_irrelevant( 0 ) && p2.is_irrelevant( 6 ) &&
        ( goal_distances( p2 , std::span< const std::int64_t >( cost ) ) ==
          std::vector< std::int64_t >{ 1 , 0 } ) ,
        "projection on the lamp 2: every outcome of the undecided effects" );
 const CausalGraph cg = causal_graph( d );
 check( ( cg.pre[ 1 ] == Values{ 0 , 2 } ) &&
        ( cg.pre[ 2 ] == Values{ 0 , 1 } ) &&
        ( cg.pre[ 3 ] == Values{ 0 , 1 } ) && cg.pre[ 0 ].empty() &&
        ( cg.eff[ 1 ] == Values{ 2 , 3 } ) ,
        "causal_graph: the arcs of the conditions" );
 const std::vector< Values > two{ { 1 } , { 2 } , { 3 } , { 0 , 1 } ,
                                  { 1 , 2 } , { 1 , 3 } , { 0 , 2 } ,
                                  { 2 , 3 } , { 0 , 3 } };
 CondTask plain = d;
 for( auto & op : plain.ops )
  op.cond.clear();
 check( ( interesting_patterns( d ) == two ) &&
        ( std::ranges::count( interesting_patterns( plain ) ,
                              Values{ 0 , 1 } ) == 0 ) ,
        "interesting patterns: the position with each lamp, by the "
        "conditions only" );
 std::string what;
 check( check_cond_task( d , 1 , what ) ,
        "the lamps: the projections, the moves and the saturated cost "
        "partitionings" + ( what.empty() ? "" : " (" + what + ")" ) );
 std::vector< Space > spaces;
 for( const auto & p : two )
  spaces.push_back( projection( d , p ) );
 std::vector< std::uint64_t > at;
 for( const auto & x : spaces )
  at.push_back( x.abstract_state( d.init ) );
 Values id( spaces.size() );
 std::iota( id.begin() , id.end() , 0u );
 const double h0 = scp_value( std::span< const Space >( spaces ) , id ,
                              std::span< const std::uint64_t >( at ) ,
                              std::span< const std::int64_t >( cost ) );
 check( ( h0 > 0 ) && ( h0 <= 7 ) , "the lamps: the saturated cost "
        "partitioning of the interesting patterns in ( 0 , h* ]" );
 std::cout << "  the lamps: h = " << h0 << " of h* = 7 at the start"
           << std::endl;

 // the random tasks
 std::mt19937_64 g( 2027 );
 std::size_t tasks = 0 , failed = 0;
 for( ; tasks < 300 ; ++tasks ) {
  const CondTask t = random_cond_task( g );
  if( ! check_cond_task( t , tasks , what ) ) {
   if( failed++ == 0 )
    std::cout << "  random task " << tasks << ": " << what << std::endl;
   }
  }
 check( failed == 0 , "300 random tasks: the projections, the moves and "
                      "the saturated cost partitionings" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the diverse orders: on the 8-puzzle 3-3-2 with the blank, the climb
// never below the greedy order and against the best of the 6 orders; the
// same orders for a seed; the budgets; the store admissible and consistent
// on all the states, and never below its first order alone; on the
// 15-puzzle, 5 patterns of 3 tiles with the blank, admissible on the 100
// instances of Korf; on the cube, 3 small abstractions, admissible and
// consistent on the cubes within 4 moves

void test_diverse_orders( const std::string & data )
{
 // the 8-puzzle
 const auto dist = eight_distances( EightPuzzle( EightPuzzle::korf_goal() ) );
 const std::vector< Tile8 > a8{ Tile8( { 1 , 2 , 3 } , true ) ,
                                Tile8( { 4 , 5 , 6 } , true ) ,
                                Tile8( { 7 , 8 } , true ) };
 const std::span< const Tile8 > s8( a8 );
 const std::vector< std::int64_t > c8( a8[ 0 ].num_labels() , 1 );
 const std::span< const std::int64_t > sc8( c8 );
 {
  bool above = true , counted = true;
  std::size_t best = 0 , states = 0;
  for( const auto & [ s , d ] : eight_sample( dist ) ) {
   std::vector< std::uint64_t > at;
   for( const Tile8 & x : a8 )
    at.push_back( x.abstract_state( s ) );
   const std::span< const std::uint64_t > sa( at );
   const auto g = greedy_order( s8 , sa , sc8 );
   std::size_t steps = 0;
   const auto o = hill_climb_order( s8 , g , sa , sc8 , 0 , 0 , &steps );
   const double vg = scp_value( s8 , g , sa , sc8 ) ,
                vo = scp_value( s8 , o , sa , sc8 );
   std::vector< std::uint32_t > p{ 0 , 1 , 2 };
   double vb = 0;
   do
    vb = std::max( vb , scp_value( s8 , p , sa , sc8 ) );
   while( std::next_permutation( p.begin() , p.end() ) );
   above = above && ( vo >= vg ) && ( vo <= vb );
   counted = counted && ( steps >= 3 );
   best += vo == vb ? 1 : 0;
   ++states;
   }
  check( above , "hill climbing: never below the greedy order, never above "
                 "the best of the 6" );
  check( counted , "hill climbing: at least one scan of the 3 swaps" );
  std::cout << "  hill climbing on the 8-puzzle 3-3-2: the best of the 6 "
            << "orders at " << best << " of " << states << " states"
            << std::endl;
  }
 const EightPuzzle p8( walk8( { 1 , 2 , 5 , 4 , 3 , 6 , 7 , 8 , 5 , 2 , 1 ,
                                0 } ) );
 const std::uint64_t init8 = p8.initial_state();
 const auto walks8 = [ & ]( std::mt19937_64 & gen , double h0 ) {
  return( random_walk_state( p8 , walk_length( h0 , 1 ) , gen ) );
  };
 DiverseOrdersOptions o8;
 o8.samples = 300;
 o8.max_candidates = 40;
 o8.seed = 5;
 CostPartitionStore< std::uint64_t > one( s8 ) , st( s8 ) , again( s8 );
 DiverseOrdersOptions first = o8;
 first.max_candidates = 0;
 const auto r1 = diversify( one , s8 , sc8 , init8 , walks8 , first );
 check( ( r1.candidates == 1 ) && ( r1.kept == 1 ) &&
        ( one.num_orders() == 1 ) && ( r1.bytes == one.bytes() ) ,
        "diverse orders: no candidates, the first order only" );
 const auto r = diversify( st , s8 , sc8 , init8 , walks8 , o8 );
 const auto ra = diversify( again , s8 , sc8 , init8 , walks8 , o8 );
 check( same_tables( st , again ) && ( r.kept == ra.kept ) &&
        ( r.climb_steps == ra.climb_steps ) ,
        "diverse orders: the same orders for a seed" );
 check( ( r.candidates == 41 ) && ( r.kept == st.num_orders() ) &&
        ( r.kept > 1 ) && ( r.bytes == st.bytes() ) ,
        "diverse orders: 40 candidates after the first, the counts" );
 {
  bool admissible = true , cons = true , above = true , strict = false;
  std::uint64_t s1 = 0 , sn = 0;
  for( const auto & [ s , d ] : dist ) {
   const std::int64_t hs = st( s ) , h1 = one( s );
   admissible = admissible && ( hs <= d );
   above = above && ( hs >= h1 );
   strict = strict || ( hs > h1 );
   s1 += std::uint64_t( h1 );
   sn += std::uint64_t( hs );
   p8.for_each_successor( s , 0 , [ & ]( std::uint64_t t , int , int ) {
    cons = cons && ( hs <= 1 + st( t ) );
    } );
   }
  check( admissible && cons , "diverse orders: admissible and consistent "
                              "on all the 9! / 2 states" );
  check( above && strict , "diverse orders: never below the first order, "
                           "above somewhere" );
  bool sizes = true;
  for( std::size_t k = 0 ; k < st.num_orders() ; ++k )
   for( std::size_t i = 0 ; i < st.num_abstractions() ; ++i )
    sizes = sizes && ( st.table( k , i ).empty() ||
                       ( st.table( k , i ).size() == s8[ i ].size() ) );
  check( sizes && ( st.bytes() <= table_bytes( st ) ) ,
         "diverse orders: each table of an order whole or not stored, the "
         "bytes stored at most theirs" );
  std::cout << "  diverse orders on the 8-puzzle: " << r.kept << " of "
            << r.candidates << " kept, " << r.climb_steps
            << " neighbours; sum of h over 9!/2 states, first order " << s1
            << ", all " << sn << std::endl;
  }
 // the budgets
 {
  const std::size_t b1 = one.bytes();
  for( const auto & [ what , field ] : std::vector< std::pair< std::string ,
                                         int > >{ { "max_orders" , 0 } ,
                                                  { "max_bytes" , 1 } ,
                                                  { "max_time" , 2 } } ) {
   DiverseOrdersOptions o = o8;
   if( field == 0 )
    o.max_orders = 3;
   else
    if( field == 1 )
     o.max_bytes = 2 * b1;
    else
     o.max_time = 1e-9;
   CostPartitionStore< std::uint64_t > x( s8 );
   const auto rx = diversify( x , s8 , sc8 , init8 , walks8 , o );
   const bool ok = field == 0 ? ( x.num_orders() ==
                                  std::min< std::size_t >( 3 , r.kept ) )
                   : field == 1 ? ( x.num_orders() ==
                                    std::min< std::size_t >( 2 , r.kept ) ) &&
                                  ( rx.bytes <= o.max_bytes )
                   : ( x.num_orders() == 1 );
   check( ok && ( rx.kept == x.num_orders() ) ,
          "diverse orders: the budget " + what );
   }
  // a store with an order already: the first order through the filter
  CostPartitionStore< std::uint64_t > x( s8 );
  x.add_order( saturated_partition( s8 , std::span< const std::uint32_t >(
                                          random_order( 3 , 9 ) ) , sc8 ) );
  const auto rx = diversify( x , s8 , sc8 , init8 , walks8 , o8 );
  check( rx.kept + 1 == x.num_orders() ,
         "diverse orders: a store not empty keeps its orders" );
  bool thrown = false;
  try {
   CostPartitionStore< std::uint64_t > y( std::span< const Tile8 >(
                                           a8.data() , 2 ) );
   static_cast< void >( diversify( y , s8 , sc8 , init8 , walks8 , o8 ) );
   }
  catch( std::invalid_argument & ) {
   thrown = true;
   }
  check( thrown , "diverse orders: one space per abstraction" );
  }

 // the 15-puzzle
 {
  const auto inst = korf( data );
  const std::vector< Tile15 > a{ Tile15( { 1 , 2 , 3 } , true ) ,
                                 Tile15( { 4 , 5 , 6 } , true ) ,
                                 Tile15( { 7 , 8 , 9 } , true ) ,
                                 Tile15( { 10 , 11 , 12 } , true ) ,
                                 Tile15( { 13 , 14 , 15 } , true ) };
  const std::span< const Tile15 > sa( a );
  const std::vector< std::int64_t > c( a[ 0 ].num_labels() , 1 );
  const std::span< const std::int64_t > sc( c );
  const FifteenPuzzle p( inst[ std::size_t( easy_korf[ 0 ] - 1 ) ].board );
  const auto walks = [ & ]( std::mt19937_64 & gen , double h0 ) {
   return( random_walk_state( p , walk_length( h0 , 1 ) , gen ) );
   };
  DiverseOrdersOptions o;
  o.samples = 200;
  o.max_candidates = light_run() ? 2 : 8;
  o.climb_steps = 20;
  CostPartitionStore< FifteenPuzzle::state_type > f1( sa ) , fn( sa );
  DiverseOrdersOptions o1 = o;
  o1.max_candidates = 0;
  static_cast< void >( diversify( f1 , sa , sc , p.initial_state() , walks ,
                                  o1 ) );
  const auto rn = diversify( fn , sa , sc , p.initial_state() , walks , o );
  bool admissible = true , above = true;
  std::int64_t s1 = 0 , sn = 0;
  for( const auto & k : inst ) {
   const auto s = FifteenPuzzle( k.board ).initial_state();
   admissible = admissible && ( fn( s ) <= k.cost );
   above = above && ( fn( s ) >= f1( s ) );
   s1 += f1( s );
   sn += fn( s );
   }
  check( admissible && above , "diverse orders on the 15-puzzle: "
                               "admissible on the 100 instances of Korf, "
                               "never below the first order" );
  std::cout << "  diverse orders on the 15-puzzle, 5 patterns of 3 tiles: "
            << rn.kept << " of " << rn.candidates << " kept; sum of h on "
            << "the 100 instances, first order " << s1 << ", all " << sn
            << std::endl;
  }

 // the cube
 {
  const auto a = cube_abstractions();
  const std::span< const CubeAbstraction > sa( a );
  const std::vector< std::int64_t > c( RubiksCube::moves , 1 );
  const std::span< const std::int64_t > sc( c );
  const auto ball = cube_ball( 4 );
  const RubiksCube p( RubiksCube::random_walk( 20 , 3 ) );
  const auto walks = [ & ]( std::mt19937_64 & gen , double h0 ) {
   return( random_walk_state( p , walk_length( h0 , 1 ) , gen ) );
   };
  DiverseOrdersOptions o;
  o.samples = 300;
  o.max_candidates = 30;
  CostPartitionStore< Cube > c1( sa ) , cn( sa );
  DiverseOrdersOptions o1 = o;
  o1.max_candidates = 0;
  static_cast< void >( diversify( c1 , sa , sc , p.initial_state() , walks ,
                                  o1 ) );
  const auto rn = diversify( cn , sa , sc , p.initial_state() , walks , o );
  bool admissible = true , cons = true , above = true;
  std::int64_t s1 = 0 , sn = 0;
  for( const auto & [ s , d ] : ball ) {
   const std::int64_t hs = cn( s );
   admissible = admissible && ( hs <= d );
   above = above && ( hs >= c1( s ) );
   for( int m = 0 ; m < RubiksCube::moves ; ++m )
    cons = cons && ( hs <= 1 + cn( RubiksCube::apply( s , m ) ) );
   s1 += c1( s );
   sn += hs;
   }
  check( cn( RubiksCube::solved() ) == 0 , "diverse orders on the cube: "
                                           "h = 0 at the goal" );
  check( admissible && cons && above ,
         "diverse orders on the cube: admissible and consistent within 4 "
         "moves, never below the first order" );
  std::cout << "  diverse orders on the cube: " << rn.kept << " of "
            << rn.candidates << " kept; sum of h on the " << ball.size()
            << " cubes within 4 moves, first order " << s1 << ", all " << sn
            << std::endl;
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the store: on the 8-puzzle 3-3-2 with the blank, 30 random orders, one
// of them twice, an order whose only table is all 0 and one with negative
// entries; the value at every state that of the tables as given, each
// table stored once and the table of 0 not at all, and value_at( r , b )
// for every b from 0 to the distance: v if v <= b, else in ( b , v ]

void test_cp_store( const std::string & )
{
 const auto dist = eight_distances( EightPuzzle( EightPuzzle::korf_goal() ) );
 const std::vector< Tile8 > a{ Tile8( { 1 , 2 , 3 } , true ) ,
                               Tile8( { 4 , 5 , 6 } , true ) ,
                               Tile8( { 7 , 8 } , true ) };
 const std::span< const Tile8 > sa( a );
 const std::vector< std::int64_t > c( a[ 0 ].num_labels() , 1 );
 const std::span< const std::int64_t > sc( c );
 using Tables = std::vector< std::vector< std::int32_t > >;
 std::vector< Tables > raw;
 for( std::uint64_t seed = 1 ; seed <= 30 ; ++seed )
  raw.push_back( saturated_partition( sa , std::span< const std::uint32_t >(
                                            random_order( 3 , seed ) ) ,
                                      sc ) );
 raw.push_back( raw[ 4 ] );
 Tables zero( 3 );
 zero[ 1 ].assign( a[ 1 ].size() , 0 );
 raw.push_back( zero );
 Tables minus = raw[ 0 ];
 for( auto & x : minus[ 0 ] )
  if( x != cp_dead_end )
   x -= 1;
 raw.push_back( minus );
 CostPartitionStore< std::uint64_t > st( sa );
 std::size_t plain = 0 , before = 0 , after = 0;
 for( std::size_t k = 0 ; k < raw.size() ; ++k ) {
  if( k == 30 )
   before = st.bytes();
  st.add_order( raw[ k ] );
  if( k == 31 )
   after = st.bytes();
  for( const auto & t : raw[ k ] )
   plain += t.size() * sizeof( std::int32_t );
  }
 bool shared = after == before;
 for( std::size_t i = 0 ; i < 3 ; ++i )
  shared = shared && ( st.table( 30 , i ).data() ==
                       st.table( 4 , i ).data() );
 check( shared && st.table( 31 , 1 ).empty() && st.table( 31 , 0 ).empty() ,
        "the store: a table already there shared, one of 0 not stored" );
 check( ( st.bytes() < plain ) && ( st.bytes() > 0 ) ,
        "the store: bytes() below the bytes of the tables given" );
 bool same = true , bounded = true;
 std::vector< std::uint64_t > r( 3 );
 for( const auto & [ s , d ] : dist ) {
  st.abstract_states( s , std::span< std::uint64_t >( r ) );
  const std::span< const std::uint64_t > sr( r );
  double ref = 0;
  for( const auto & t : raw ) {
   const double x = CostPartitionStore< std::uint64_t >::order_value(
                     t , 1 , sr );
   if( x != -std::numeric_limits< double >::infinity() )
    ref = std::max( ref , x );
   }
  const double v = st.value_at( sr );
  same = same && ( v == ref ) && ( st.value( s ) == v );
  for( int b = 0 ; b <= d ; ++b ) {
   const double w = st.value_at( sr , double( b ) );
   bounded = bounded && ( ( v <= b ) ? ( w == v )
                                     : ( ( w > b ) && ( w <= v ) ) ) &&
             ( st.value( s , double( b ) ) == w );
   }
  }
 check( same , "the store: the value of the tables as given, at all the "
               "9! / 2 states" );
 check( bounded , "the store: value_at( r , b ) is v if v <= b, else in "
                  "( b , v ], for every b up to the distance" );
 std::cout << "  the store: " << st.num_orders() << " orders, "
           << st.bytes() << " bytes stored of " << plain << " given"
           << std::endl;
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File diverse.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
