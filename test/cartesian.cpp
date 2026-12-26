/*--------------------------------------------------------------------------*/
/*--------------------------- File cartesian.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The case of the tester of PBeFS [see test.cpp] for the Cartesian
 * abstractions of a FactoredDomain [see CartesianAbstraction.h] and the
 * store of the dead ends [see DeadEndStore.h].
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

#include "PBeFS/astar/CartesianAbstraction.h"

#include "PBeFS/astar/DeadEndStore.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// a toy factored problem of the variables x0 in [ 0 , 4 ), x1 in [ 0 , 3 )
/// and x2 in [ 0 , 2 ), the state being x0 + 4 x1 + 12 x2; the operator 6
/// sets x2 = 1 for good, and is a trap for a goal x2 = 0. It is also a
/// Domain, of zero heuristic, so that it can be searched.
class Toy {

 public:

 using state_type = std::uint32_t;
 using cost_type = int;

 struct Op {
  std::vector< FactoredFact > pre;
  std::vector< FactoredFact > eff;
  int cost;
  };

 explicit Toy( std::uint32_t init = 0 ) : f_init( init ) {
  ops = { { { { 0 , 0 } } , { { 0 , 1 } } , 1 } ,
          { { { 0 , 1 } } , { { 0 , 2 } } , 2 } ,
          { { { 0 , 2 } } , { { 0 , 3 } } , 1 } ,
          { { { 0 , 3 } } , { { 0 , 0 } } , 1 } ,
          { { { 0 , 1 } } , { { 1 , 1 } } , 1 } ,
          { { { 0 , 3 } , { 1 , 1 } } , { { 1 , 2 } } , 3 } ,
          { { { 1 , 2 } } , { { 2 , 1 } } , 0 } ,
          { { { 1 , 2 } , { 2 , 0 } } , { { 1 , 0 } } , 1 } ,
          { { { 0 , 2 } , { 2 , 0 } } , { { 0 , 0 } } , 4 } };
  goal = { { 0 , 0 } , { 1 , 2 } , { 2 , 0 } };
  }

 // the factored domain
 [[nodiscard]] std::size_t num_variables( void ) const { return( 3 ); }
 [[nodiscard]] std::size_t range( std::uint32_t v ) const {
  return( v == 0 ? 4 : v == 1 ? 3 : 2 );
  }
 [[nodiscard]] state_type initial_state( void ) const { return( f_init ); }
 [[nodiscard]] std::uint32_t value( state_type s , std::uint32_t v ) const {
  return( v == 0 ? s % 4 : v == 1 ? ( s / 4 ) % 3 : s / 12 );
  }
 [[nodiscard]] std::size_t num_operators( void ) const {
  return( ops.size() );
  }
 [[nodiscard]] cost_type operator_cost( std::uint32_t o ) const {
  return( ops[ o ].cost );
  }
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

 // the moves: f( t , o ) for each operator o applicable in s
 template< class F >
 void for_each_move( state_type s , F && f ) const {
  for( std::uint32_t o = 0 ; o < ops.size() ; ++o ) {
   bool ok = true;
   for( const auto & x : ops[ o ].pre )
    ok = ok && ( value( s , x.var ) == x.value );
   if( ! ok )
    continue;
   std::uint32_t x[ 3 ] = { value( s , 0 ) , value( s , 1 ) ,
                            value( s , 2 ) };
   for( const auto & e : ops[ o ].eff )
    x[ e.var ] = e.value;
   f( state_type( x[ 0 ] + 4 * x[ 1 ] + 12 * x[ 2 ] ) , o );
   }
  }

 // the domain
 [[nodiscard]] bool is_goal( state_type s ) const {
  for( const auto & x : goal )
   if( value( s , x.var ) != x.value )
    return( false );
  return( true );
  }
 [[nodiscard]] std::uint64_t hash( state_type s ) const { return( s ); }
 [[nodiscard]] cost_type heuristic( state_type ) const { return( 0 ); }
 template< class F >
 void for_each_successor( state_type s , cost_type , F && f ) const {
  for_each_move( s , [ & ]( state_type t , std::uint32_t o ) {
   f( t , ops[ o ].cost , 0 );
   } );
  }

 std::vector< Op > ops;                          ///< the operators
 std::vector< FactoredFact > goal;               ///< the goal

 private:

 state_type f_init;                              ///< the initial state

 };  // end( class( Toy ) )

static_assert( FactoredDomain< Toy > && Domain< Toy > );

constexpr std::uint32_t toy_states = 24;

// the goal distances of all the states of the toy under cost, towards the
// states of the Cartesian set g, cp_infinity for the dead ends
std::vector< std::int64_t > toy_distances( const Toy & d ,
                                           const CartesianGoal & g ,
                                           const std::vector< std::int64_t > &
                                           cost )
{
 std::vector< std::int64_t > h( toy_states , cp_infinity );
 for( std::uint32_t s = 0 ; s < toy_states ; ++s ) {
  bool goal = true;
  for( std::uint32_t v = 0 ; v < 3 ; ++v )
   if( ! g.values[ v ].empty() )
    goal = goal && ( std::find( g.values[ v ].begin() , g.values[ v ].end() ,
                                d.value( s , v ) ) != g.values[ v ].end() );
  if( goal )
   h[ s ] = 0;
  }
 for( bool changed = true ; changed ; ) {        // Bellman-Ford
  changed = false;
  for( std::uint32_t s = 0 ; s < toy_states ; ++s )
   d.for_each_move( s , [ & ]( std::uint32_t t , std::uint32_t o ) {
    if( ( h[ t ] < cp_infinity ) && ( cost[ o ] < cp_infinity ) &&
        ( h[ t ] + cost[ o ] < h[ s ] ) ) {
     h[ s ] = h[ t ] + cost[ o ];
     changed = true;
     }
    } );
  }
 return( h );
 }

/// a small factored task: the ranges of its variables, its operators, its
/// goal and its initial state, a state being the number of its values in
/// mixed radix, the first variable the least significant
class Small {

 public:

 using state_type = std::uint32_t;
 using cost_type = int;

 struct Op {
  std::vector< FactoredFact > pre;
  std::vector< FactoredFact > eff;
  int cost;
  };

 [[nodiscard]] std::size_t num_variables( void ) const {
  return( ranges.size() );
  }
 [[nodiscard]] std::size_t range( std::uint32_t v ) const {
  return( ranges[ v ] );
  }
 [[nodiscard]] state_type initial_state( void ) const { return( init ); }
 [[nodiscard]] std::uint32_t value( state_type s , std::uint32_t v ) const {
  for( std::uint32_t u = 0 ; u < v ; ++u )
   s /= ranges[ u ];
  return( s % ranges[ v ] );
  }
 [[nodiscard]] std::size_t num_operators( void ) const {
  return( ops.size() );
  }
 [[nodiscard]] cost_type operator_cost( std::uint32_t o ) const {
  return( ops[ o ].cost );
  }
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

 /// the number of the states
 [[nodiscard]] std::uint32_t states( void ) const {
  std::uint32_t n = 1;
  for( auto r : ranges )
   n *= r;
  return( n );
  }

 /// the goal distances of all the states, cp_infinity for the dead ends
 [[nodiscard]] std::vector< std::int64_t > distances( void ) const {
  const std::uint32_t n = states();
  std::vector< std::int64_t > h( n , cp_infinity );
  for( std::uint32_t s = 0 ; s < n ; ++s ) {
   bool g = true;
   for( const auto & x : goal )
    g = g && ( value( s , x.var ) == x.value );
   if( g )
    h[ s ] = 0;
   }
  for( bool changed = true ; changed ; ) {       // Bellman-Ford
   changed = false;
   for( std::uint32_t s = 0 ; s < n ; ++s )
    for( const auto & o : ops ) {
     bool ok = true;
     for( const auto & x : o.pre )
      ok = ok && ( value( s , x.var ) == x.value );
     if( ! ok )
      continue;
     std::uint32_t t = 0 , m = 1;
     for( std::uint32_t v = 0 ; v < ranges.size() ; ++v ) {
      std::uint32_t x = value( s , v );
      for( const auto & e : o.eff )
       if( e.var == v )
        x = e.value;
      t += m * x;
      m *= ranges[ v ];
      }
     if( ( h[ t ] < cp_infinity ) && ( h[ t ] + o.cost < h[ s ] ) ) {
      h[ s ] = h[ t ] + o.cost;
      changed = true;
      }
     }
   }
  return( h );
  }

 std::vector< std::uint32_t > ranges;            ///< the ranges
 std::vector< Op > ops;                          ///< the operators
 std::vector< FactoredFact > goal;               ///< the goal
 state_type init = 0;                            ///< the initial state

 };  // end( class( Small ) )

static_assert( FactoredDomain< Small > );

/// true if the saturated cost partitioning over the exported Cartesian
/// abstractions of the goal facts of d, in each order of orders, is at most
/// the goal distance of every state of d; h0 is the value of the last
/// order at the initial state
bool small_admissible( const Small & d ,
                       const std::vector< std::vector< std::uint32_t > > &
                       orders , std::int64_t & h0 )
{
 std::vector< std::int64_t > c( d.num_operators() );
 for( std::uint32_t o = 0 ; o < c.size() ; ++o )
  c[ o ] = d.operator_cost( o );
 const std::span< const std::int64_t > sc( c );
 const auto goals = goal_fact_goals( d );
 CartesianLimits big;
 big.max_states = 1000;
 const auto v = additive_cartesian( d , std::span< const CartesianGoal >(
                                         goals ) , sc , big );
 std::vector< ExplicitAbstraction< std::uint32_t > > x;
 for( const auto & a : v )
  x.push_back( a.explicit_abstraction() );
 const std::span< const ExplicitAbstraction< std::uint32_t > > sx( x );
 const auto hs = d.distances();
 bool ok = true;
 for( auto order : orders ) {
  order.erase( std::remove_if( order.begin() , order.end() ,
                               [ & ]( std::uint32_t i ) {
                                return( i >= x.size() ); } ) ,
               order.end() );
  CostPartitionStore< std::uint32_t > st( sx );
  st.add_order( saturated_partition( sx , std::span< const std::uint32_t >(
                                           order ) , sc ) );
  for( std::uint32_t s = 0 ; s < d.states() ; ++s )
   ok = ok && ( ( hs[ s ] == cp_infinity ) || ( st( s ) <= hs[ s ] ) );
  h0 = st( d.initial_state() );
  }
 return( ok );
 }

// the abstraction a of the toy against the distances hs under its costs
// and the least distance hinit of its initial states
void check_toy( const Toy & d , const CartesianAbstraction< Toy > & a ,
                const std::vector< std::int64_t > & hs ,
                const std::vector< std::int64_t > & cost ,
                std::int64_t hinit , const std::string & what )
{
 bool admissible = true , consistent = true , dead = true , exact = true;
 for( std::uint32_t s = 0 ; s < toy_states ; ++s ) {
  const std::int64_t h = a( s );
  admissible = admissible && ( h <= hs[ s ] );
  if( a.dead_ends()[ a.abstract_state( s ) ] )
   dead = dead && ( hs[ s ] == cp_infinity );
  d.for_each_move( s , [ & ]( std::uint32_t t , std::uint32_t o ) {
   if( ( hs[ t ] < cp_infinity ) && ( cost[ o ] < cp_infinity ) )
    consistent = consistent && ( h <= cost[ o ] + a( t ) );
   } );
  }
 if( a.exact_init() )
  exact = a.init_distance() == hinit;
 check( admissible , what + ": admissible on every state" );
 check( consistent , what + ": consistent along every move" );
 check( dead , what + ": the abstract dead ends are dead ends" );
 check( exact , what + ": exact at the initial state if so said" );
 const auto x = a.explicit_abstraction();
 const auto hx = goal_distances( x , std::span< const std::int64_t >(
                                      cost ) );
 check( ( hx == a.distances() ) && ( dead_ends( x ) == a.dead_ends() ) &&
        ( a.labelled_transitions().n == int( a.size() ) ) ,
        what + ": the export has the same distances and dead ends" );
 }

 }  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*--------------------------------- CASES ----------------------------------*/
/*--------------------------------------------------------------------------*/
// the Cartesian abstractions: on the toy, against the distances of all the
// states, with the goal of the domain, with a disjunctive Cartesian goal,
// from Cartesian sets of initial states and from a single one, additive
// over subtasks with their own initial states, within the limits, with a
// dead initial state, additive under saturated cost partitioning and in a
// CostPartitionStore, re-partitioned from their export also with an
// operator that loops where it does not move and on random small tasks;
// the dead ends published in a DeadEndStore and pruned
// by A*; on the 8-puzzle, additive over the goal facts, admissible and
// consistent on all the 9! / 2 states

void test_cartesian( const std::string & )
{
 const Toy toy;
 std::vector< std::int64_t > c( toy.num_operators() );
 for( std::uint32_t o = 0 ; o < c.size() ; ++o )
  c[ o ] = toy.operator_cost( o );
 const std::span< const std::int64_t > sc( c );
 const CartesianGoal g = CartesianGoal::of_domain( toy );
 const auto hs = toy_distances( toy , g , c );
 check( ( hs[ 0 ] == 9 ) && ( hs[ 12 ] == cp_infinity ) ,
        "the toy: h*( s0 ) = 9, x2 = 1 a dead end" );

 // unlimited: the plan traced is concrete
 CartesianLimits big;
 big.max_states = 1000;
 {
  const CartesianAbstraction< Toy > a( toy , big );
  check( a.exact_init() && ( a( 0 ) == 9 ) && ( a.size() > 1 ) ,
         "the goal of the domain: exact at s0" );
  check_toy( toy , a , hs , c , hs[ 0 ] , "the goal of the domain" );
  }

 // a disjunctive Cartesian goal: x1 in { 1 , 2 } and x2 = 1
 {
  CartesianGoal h = CartesianGoal::any( 3 );
  h.values[ 1 ] = { 1 , 2 };
  h.values[ 2 ] = { 1 };
  const auto hh = toy_distances( toy , h , c );
  const CartesianAbstraction< Toy > a( toy , h , sc , big );
  check( a.exact_init() && ( a( 0 ) == hh[ 0 ] ) && ( hh[ 0 ] == 8 ) ,
         "a disjunctive goal: exact at s0" );
  check_toy( toy , a , hh , c , hh[ 0 ] , "a disjunctive goal" );
  }

 // the initial states as a Cartesian set and as a single state: exact at
 // the best of them, admissible on every state, the single state giving
 // the abstraction of a domain that starts there
 {
  const auto least = [ & ]( const CartesianSet & i ) {
   std::int64_t m = cp_infinity;
   for( std::uint32_t s = 0 ; s < toy_states ; ++s ) {
    bool in = true;
    for( std::uint32_t v = 0 ; v < 3 ; ++v )
     in = in && ( i.values[ v ].empty() ||
                  ( std::find( i.values[ v ].begin() , i.values[ v ].end() ,
                               toy.value( s , v ) ) != i.values[ v ].end() ) );
    if( in )
     m = std::min( m , hs[ s ] );
    }
   return( m );
   };
  CartesianSet late = CartesianSet::any( 3 );      // x0 in { 2 , 3 }, x2 = 0
  late.values[ 0 ] = { 2 , 3 };
  late.values[ 2 ] = { 0 };
  CartesianSet mixed = CartesianSet::any( 3 );     // x0 = x1 = 0, any x2
  mixed.values[ 0 ] = { 0 };
  mixed.values[ 1 ] = { 0 };
  CartesianSet dead = CartesianSet::any( 3 );      // x2 = 1
  dead.values[ 2 ] = { 1 };
  for( const auto & [ i , name ] :
       std::vector< std::pair< CartesianSet , std::string > >{
        { late , "an initial set" } ,
        { mixed , "dead and live initial states" } ,
        { CartesianSet::any( 3 ) , "every state initial" } ,
        { dead , "dead initial states" } } ) {
   const CartesianAbstraction< Toy > a( toy , g , i , sc , big );
   const std::int64_t m = least( i );
   check( ( m == cp_infinity ) ? ( a.init_distance() == cp_infinity )
                               : a.exact_init() ,
          name + ": exact, or the initial states proved dead ends" );
   check_toy( toy , a , hs , c , m , name );
   }
  check( least( late ) < hs[ 0 ] , "an initial set: closer to the goal" );
  const std::uint32_t five = 1 + 4 * 1;            // x0 = 1 , x1 = 1
  const Toy from5( five );
  const CartesianAbstraction< Toy > a( toy , g , five , sc , big ) ,
                                    b( from5 , big );
  check( ( a.size() == b.size() ) && ( a.distances() == b.distances() ) &&
         ( a.init_distance() == hs[ five ] ) && a.exact_init() ,
         "a single initial state: the abstraction of the domain from it" );
  check_toy( toy , a , hs , c , hs[ five ] , "a single initial state" );
  // the subtasks of the goal facts, each from its initial states
  const auto goals = goal_fact_goals( toy );
  std::vector< CartesianSubtask > sub( goals.size() );
  for( std::size_t k = 0 ; k < sub.size() ; ++k )
   sub[ k ].goal = goals[ k ];
  sub[ 0 ].init = late;
  sub[ 2 ].init = CartesianSet::of_state( toy , five );
  const auto v = additive_cartesian( toy ,
                                     std::span< const CartesianSubtask >(
                                      sub ) , sc , big );
  const auto sum = [ & ]( std::uint32_t s ) {
   std::int64_t h = 0;
   for( const auto & x : v )
    h = ( h >= cp_infinity ) || ( x( s ) >= cp_infinity ) ? cp_infinity
        : h + x( s );
   return( h );
   };
  bool admissible = true , consistent = true;
  for( std::uint32_t s = 0 ; s < toy_states ; ++s ) {
   const std::int64_t h = sum( s );
   admissible = admissible && ( h <= hs[ s ] );
   toy.for_each_move( s , [ & ]( std::uint32_t t , std::uint32_t o ) {
    if( hs[ t ] < cp_infinity )
     consistent = consistent && ( h <= c[ o ] + sum( t ) );
    } );
   }
  check( ( v.size() == 3 ) && admissible && consistent ,
         "subtasks with their initial states: additive, admissible and "
         "consistent on every state" );
  }

 // the limits: on the states and on the bytes
 {
  CartesianLimits two;
  two.max_states = 2;
  const CartesianAbstraction< Toy > a( toy , two );
  check( ( a.size() == 2 ) && ! a.exact_init() , "2 states at most" );
  check_toy( toy , a , hs , c , hs[ 0 ] , "2 states at most" );
  CartesianLimits tiny;
  tiny.max_bytes = 1;
  const CartesianAbstraction< Toy > b( toy , tiny );
  check( ( b.size() == 1 ) && ( b.bytes() > 0 ) , "1 byte at most" );
  CartesianLimits none = big;
  none.keep_transitions = false;
  const CartesianAbstraction< Toy > e( toy , none );
  bool thrown = false;
  try {
   static_cast< void >( e.explicit_abstraction() );
   }
  catch( std::logic_error & ) {
   thrown = true;
   }
  check( thrown && ( e( 0 ) == 9 ) , "no transitions kept: no export" );
  }

 // a dead initial state, published in a store and pruned
 {
  const Toy trap( 2 * 4 + 12 );                  // x1 = 2 , x2 = 1
  const CartesianAbstraction< Toy > a( trap , big );
  check( ( a( trap.initial_state() ) == cp_infinity ) &&
         a.dead_ends()[ a.abstract_state( trap.initial_state() ) ] ,
         "a dead initial state: proved" );
  DeadEndStore< std::uint32_t > store;
  check( store.publish( a.map() , std::vector< char >( a.size() , 0 ) ) ==
         -1 , "a source with no dead end is not stored" );
  check( store.publish( a.map() , a.dead_ends() ) == 0 ,
         "a source of dead ends is stored" );
  bool safe = true , some = false;
  for( std::uint32_t s = 0 ; s < toy_states ; ++s )
   if( store.is_dead_end( s ) ) {
    safe = safe && ( hs[ s ] == cp_infinity );
    some = true;
    }
  check( safe && some && store.is_dead_end( trap.initial_state() ) ,
         "the store: dead ends only, the initial state among them" );
  const DeadEndPruningDomain< Toy > pruned( toy , store );
  static_assert( sizeof( search_node_t< DeadEndPruningDomain< Toy > > ) ==
                 sizeof( search_node_t< Toy > ) );
  const auto x = astar( toy ) , y = astar( pruned );
  check( x.solved() && y.solved() && ( x.cost == 9 ) && ( y.cost == 9 ) &&
         ( y.stats.generated < x.stats.generated ) ,
         "A* with the store: optimal, fewer states generated" );
  const auto t = cp_table( std::span< const std::int64_t >(
                            a.distances() ) );
  DeadEndStore< std::uint32_t > from_table;
  from_table.publish( a.map() , dead_ends( std::span< const std::int32_t >(
                                            t ) ) );
  bool same = true;
  for( std::uint32_t s = 0 ; s < toy_states ; ++s )
   same = same && ( from_table.is_dead_end( s ) == store.is_dead_end( s ) );
  check( same , "the dead ends of a table: those of the abstraction" );
  }

 // additive over the goal facts, as an order of a store and re-partitioned
 {
  const auto goals = goal_fact_goals( toy );
  const auto v = additive_cartesian( toy , std::span< const CartesianGoal >(
                                            goals ) , sc , big );
  std::vector< std::uint64_t > sizes;
  std::vector< CostPartitionStore< std::uint32_t >::map_type > maps;
  std::vector< std::vector< std::int32_t > > tables;
  std::vector< ExplicitAbstraction< std::uint32_t > > x;
  for( const auto & a : v ) {
   sizes.push_back( a.size() );
   maps.emplace_back( a.map() );
   tables.push_back( cp_table( std::span< const std::int64_t >(
                                a.distances() ) ) );
   x.push_back( a.explicit_abstraction() );
   }
  CostPartitionStore< std::uint32_t > st( sizes , maps );
  st.add_order( tables );
  const std::vector< std::uint32_t > back{ 2 , 1 , 0 };
  st.add_order( saturated_partition( std::span< const ExplicitAbstraction<
                                      std::uint32_t > >( x ) ,
                                     std::span< const std::uint32_t >(
                                      back ) , sc ) );
  bool sum = true , admissible = true , consistent = true;
  for( std::uint32_t s = 0 ; s < toy_states ; ++s ) {
   std::int64_t h = 0;
   for( const auto & a : v )
    h = ( h >= cp_infinity ) || ( a( s ) >= cp_infinity ) ? cp_infinity
        : h + a( s );
   const std::int64_t hst = st( s );
   sum = sum && ( ( h >= cp_infinity ) ? ( hst >= cp_infinity / 2 )
                                       : ( hst >= h ) );
   admissible = admissible && ( ( hs[ s ] == cp_infinity ) ||
                                ( hst <= hs[ s ] ) );
   toy.for_each_move( s , [ & ]( std::uint32_t t , std::uint32_t o ) {
    if( ( hs[ t ] < cp_infinity ) && ( h < cp_infinity ) ) {
     std::int64_t ht = 0;
     for( const auto & a : v )
      ht += a( t );
     consistent = consistent && ( h <= c[ o ] + ht );
     }
    } );
   }
  check( ( v.size() == 3 ) && sum ,
         "additive: the store is at least the sum of the distances" );
  check( admissible , "additive: the store with 2 orders, admissible" );
  check( consistent , "additive: the sum is consistent" );
  }

 // an operator whose moves all go away from the goal of an abstraction
 // and that has a self-loop there: x in [ 0 , 3 ), y in [ 0 , 2 ), the
 // goal x = 2 , y = 1, a: x 0 -> 1, b: x 1 -> 2, o: x = 0 and y = 1, all
 // of cost 1, h*( s0 ) = 3 by o , a , b. On x, o moves from 1 and 2 to 0,
 // whose distance is larger, and loops at 0: its saturated cost is 0, and
 // without the loop it would be -1, leaving o the cost 2 on y and the
 // value 4 at s0; and the same on random small tasks, against their goal
 // distances, over the goal facts in their order, backward and at random
 {
  Small d;
  d.ranges = { 3 , 2 };
  d.ops = { { { { 0 , 0 } } , { { 0 , 1 } } , 1 } ,
            { { { 0 , 1 } } , { { 0 , 2 } } , 1 } ,
            { {} , { { 0 , 0 } , { 1 , 1 } } , 1 } };
  d.goal = { { 0 , 2 } , { 1 , 1 } };
  std::int64_t h0 = -1;
  const bool ok = small_admissible( d , { { 0 , 1 } } , h0 );
  check( ok && ( h0 == 3 ) && ( d.distances()[ 0 ] == 3 ) ,
         "a self-loop of an operator that moves: saturated cost 0, "
         "admissible" );
  std::mt19937_64 gen( 26122026 );
  bool all = true;
  for( int k = 0 ; k < 500 ; ++k ) {
   Small r;
   const std::uint32_t n = 2 + std::uint32_t( gen() % 3 );
   for( std::uint32_t v = 0 ; v < n ; ++v )
    r.ranges.push_back( 2 + std::uint32_t( gen() % 2 ) );
   const std::uint32_t no = 3 + std::uint32_t( gen() % 7 );
   for( std::uint32_t o = 0 ; o < no ; ++o ) {
    Small::Op op;
    op.cost = int( gen() % 4 );
    for( std::uint32_t v = 0 ; v < n ; ++v ) {
     const auto x = std::uint32_t( gen() % r.ranges[ v ] );
     const auto y = ( x + 1 + std::uint32_t( gen() % ( r.ranges[ v ] - 1 ) )
                    ) % r.ranges[ v ];
     switch( gen() % 6 ) {
      case( 0 ): op.pre.push_back( { v , x } ); break;   // prevail
      case( 1 ): op.pre.push_back( { v , x } );          // x -> y
                 op.eff.push_back( { v , y } ); break;
      case( 2 ): op.eff.push_back( { v , y } ); break;   // any -> y
      default: break;
      }
     }
    if( op.eff.empty() )
     op.eff.push_back( { 0 , std::uint32_t( gen() % r.ranges[ 0 ] ) } );
    r.ops.push_back( std::move( op ) );
    }
   for( std::uint32_t v = 0 ; v < n ; ++v )
    if( ( v == 0 ) || ( gen() % 2 ) )
     r.goal.push_back( { v , std::uint32_t( gen() % r.ranges[ v ] ) } );
   r.init = std::uint32_t( gen() % r.states() );
   std::vector< std::uint32_t > fwd( r.goal.size() );
   std::iota( fwd.begin() , fwd.end() , 0 );
   const std::vector< std::uint32_t > bwd( fwd.rbegin() , fwd.rend() );
   all = small_admissible( r , { fwd , bwd , random_order( fwd.size() ,
                                                           gen() ) } , h0 ) &&
         all;
   }
  check( all , "random small tasks: the saturated cost partitionings over "
         "the exported Cartesian abstractions, admissible" );
  }

 // the errors
 {
  bool neg = false , bad = false;
  std::vector< std::int64_t > m = c;
  m[ 0 ] = -1;
  try {
   static_cast< void >( CartesianAbstraction< Toy >(
                         toy , g , std::span< const std::int64_t >( m ) ) );
   }
  catch( std::invalid_argument & ) {
   neg = true;
   }
  try {
   static_cast< void >( CartesianAbstraction< Toy >(
                         toy , CartesianGoal::any( 2 ) , sc ) );
   }
  catch( std::invalid_argument & ) {
   bad = true;
   }
  check( neg && bad , "a negative cost and a short goal are refused" );
  }

 // the 8-puzzle: additive over the goal facts of the tiles
 {
  using View = TileFactoredView< 3 , 3 >;
  // the refinement traces its plans from a state 12 moves from the goal
  const View view( walk8( { 1 , 2 , 5 , 4 , 3 , 6 , 7 , 8 , 5 , 2 , 1 , 0 } ) ,
                   EightPuzzle::korf_goal() );
  const auto dist = eight_distances( EightPuzzle( EightPuzzle::korf_goal() ) );
  std::vector< std::int64_t > cv( view.num_operators() , 1 );
  const auto goals = goal_fact_goals( view );
  CartesianLimits l;
  l.max_states = 2000;
  const auto v = additive_cartesian( view , std::span< const CartesianGoal >(
                                             goals ) ,
                                     std::span< const std::int64_t >( cv ) ,
                                     l );
  const EightPuzzle any( EightPuzzle::korf_goal() );
  bool admissible = true , consistent = true;
  std::int64_t total = 0;
  auto sum = [ & ]( std::uint64_t s ) {
   std::int64_t h = 0;
   for( const auto & a : v )
    h += a( s );
   return( h );
   };
  for( const auto & [ s , d ] : dist ) {
   const std::int64_t h = sum( s );
   total += h;
   admissible = admissible && ( h <= d );
   any.for_each_successor( s , 0 , [ & ]( std::uint64_t t , int , int ) {
    consistent = consistent && ( h <= 1 + sum( t ) );
    } );
   }
  check( ( v.size() == goals.size() ) && ( total > 0 ) &&
         ( sum( view.initial_state() ) > 0 ) && admissible ,
         "8-puzzle: the Cartesian abstractions of the goal facts, "
         "admissible" );
  check( consistent , "8-puzzle: consistent along every move" );
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File cartesian.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
