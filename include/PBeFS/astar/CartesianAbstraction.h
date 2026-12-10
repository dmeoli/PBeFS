/*--------------------------------------------------------------------------*/
/*----------------------- File CartesianAbstraction.h ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the Cartesian abstractions of a FactoredDomain [see
 * FactoredDomain.h] refined by counterexamples (CEGAR, Seipp and Helmert,
 * JAIR 2018): the goal CartesianGoal, a Cartesian set of states, the
 * limits CartesianLimits, the refinement hierarchy CartesianHierarchy and
 * its map CartesianMap, the class CartesianAbstraction, and the function
 * additive_cartesian(), the abstractions of several goals under saturated
 * cost partitioning.
 *
 * An abstract state is a Cartesian set \f$ a = A_0 \times \cdots \times
 * A_{n-1} \f$, \f$ \emptyset \neq A_v \subseteq D_v \f$, and the abstract
 * states partition the states of the domain. With \f$ pre_v( o ) \f$ the
 * value that o asks of v, if any, and \f$ eff_v( o ) \f$ the value that it
 * gives v, if any, o has a transition from a to b if, for each variable v,
 * \f$ pre_v( o ) \in A_v \f$ when it is defined, and \f$ eff_v( o ) \in
 * B_v \f$ when it is defined, or else \f$ pre_v( o ) \in B_v \f$ when that
 * is defined, or else \f$ A_v \cap B_v \neq \emptyset \f$: exactly when o
 * leads from a state of a to one of b. The goal is a Cartesian set
 * \f$ G = G_0 \times \cdots \times G_{n-1} \f$ (a partial assignment, if
 * each \f$ G_v \f$ is \f$ D_v \f$ or a single value), and a is an abstract
 * goal if \f$ A_v \cap G_v \neq \emptyset \f$ for each v. The abstraction
 * is then an Abstraction of the states of the domain [see
 * CostPartitioning.h], whose labels are the operators, with no state
 * pruned: its goal distances are admissible and consistent on every
 * state, and infinite only on dead ends.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Università di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ DEFINITIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __PBeFS_CartesianAbstraction
 #define __PBeFS_CartesianAbstraction
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <chrono>

#include <cstddef>

#include <cstdint>

#include <functional>

#include <memory>

#include <queue>

#include <span>

#include <stdexcept>

#include <string>

#include <utility>

#include <vector>

#include "PBeFS/astar/CostPartitioning.h"

#include "PBeFS/astar/FactoredDomain.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*-------------------------- STRUCT CartesianGoal --------------------------*/
/*--------------------------------------------------------------------------*/
/// a goal given as a Cartesian set of states
/** values[ v ] lists the values of \f$ G_v \f$, those that a goal state may
 * give the variable v, an empty list standing for \f$ D_v \f$: a partial
 * assignment fixes one value of each of its variables, and a disjunction of
 * values of one variable (e.g., "the package is in a truck") is a list of
 * several. */

struct CartesianGoal {
 std::vector< std::vector< std::uint32_t > > values;  ///< by variable

 /// the goal of no condition on n variables
 static CartesianGoal any( std::size_t n ) {
  CartesianGoal g;
  g.values.resize( n );
  return( g );
  }

 /// the goal of the partial assignment p on n variables
 static CartesianGoal of_facts( std::size_t n ,
                                std::span< const FactoredFact > p ) {
  CartesianGoal g = any( n );
  for( const FactoredFact & f : p )
   g.values.at( f.var ).assign( 1 , f.value );
  return( g );
  }

 /// the goal of the FactoredDomain d
 template< FactoredDomain D >
 static CartesianGoal of_domain( const D & d ) {
  CartesianGoal g = any( d.num_variables() );
  d.for_each_goal_fact( [ & ]( std::uint32_t v , std::uint32_t x ) {
   g.values.at( v ).assign( 1 , x );
   } );
  return( g );
  }
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the goals of the facts of the goal of d, one each, in its order (the
/// subtasks of the additive Cartesian abstractions)

template< FactoredDomain D >
[[nodiscard]] std::vector< CartesianGoal > goal_fact_goals( const D & d )
{
 std::vector< CartesianGoal > g;
 d.for_each_goal_fact( [ & ]( std::uint32_t v , std::uint32_t x ) {
  const FactoredFact f{ v , x };
  g.push_back( CartesianGoal::of_facts( d.num_variables() ,
                                        std::span< const FactoredFact >(
                                         &f , 1 ) ) );
  } );
 return( g );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- STRUCT CartesianLimits -------------------------*/
/*--------------------------------------------------------------------------*/
/// the limits of the refinement of a CartesianAbstraction
/** They are tested before each split, so that the last split may exceed
 * the limits on the transitions and on the bytes. The bytes are those of
 * the transition system under refinement and of the hierarchy, as counted
 * by CartesianAbstraction::bytes(). */

//! [heuristics-sig-cartesianlimits]
struct CartesianLimits {
 std::size_t max_states = 1000;           ///< the most abstract states
 std::size_t max_transitions = 1000000;   ///< the most transitions
 std::size_t max_bytes = 0;               ///< the most bytes, 0 for none
 double max_time = 0;                     ///< the seconds, 0 for no limit
 /// keep the transitions for the export [see
 /// CartesianAbstraction::explicit_abstraction()]
 bool keep_transitions = true;
 };
//! [heuristics-sig-cartesianlimits]

/*--------------------------------------------------------------------------*/
/*----------------------- STRUCT CartesianHierarchy ------------------------*/
/*--------------------------------------------------------------------------*/
/// the refinement hierarchy of a Cartesian abstraction
/** A binary tree whose leaves are the abstract states and whose inner
 * nodes are the splits: the node k of the split of the variable var
 * sends a state to right if split[ first + s[ var ] ] is set, to left
 * otherwise; a leaf has var = -1 and its abstract state in left. A state
 * reaches its leaf of depth k in k steps, reading only the variables of
 * the splits on its way. */

struct CartesianHierarchy {
 /// a node
 struct Node {
  std::int32_t var;       ///< the variable split, -1 on a leaf
  std::int32_t first;     ///< its values in split
  std::int32_t left;      ///< the child, or the abstract state of a leaf
  std::int32_t right;     ///< the child of the values of the split
  };

 std::vector< Node > node;             ///< the nodes, the root first
 std::vector< char > split;            ///< the values of the splits

 /// the abstract state of the state whose value of v is value( v )
 template< class F >
 [[nodiscard]] std::uint32_t state_of( F && value ) const {
  std::size_t k = 0;
  while( node[ k ].var >= 0 ) {
   const Node & x = node[ k ];
   k = std::size_t( split[ std::size_t( x.first ) +
                           std::size_t( value( std::uint32_t( x.var ) ) ) ]
                    ? x.right : x.left );
   }
  return( std::uint32_t( node[ k ].left ) );
  }
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the map of a Cartesian abstraction of the FactoredDomain D
/** It refers to d, which must outlive it, and shares the hierarchy, so
 * that it may be copied into a CostPartitionStore or a DeadEndStore and
 * kept after the abstraction is gone. */

template< FactoredDomain D >
class CartesianMap {

 public:

 /// the map of the hierarchy h over the states of d
 CartesianMap( const D & d ,
               std::shared_ptr< const CartesianHierarchy > h )
  : p_d( &d ) , p_h( std::move( h ) ) {}

 /// the abstract state of s
 [[nodiscard]] std::uint64_t operator()( const typename D::state_type & s )
  const {
  return( p_h->state_of( [ & ]( std::uint32_t v ) {
   return( std::uint32_t( p_d->value( s , v ) ) );
   } ) );
  }

 /// the abstract state of the state whose values are x [see
 /// factored_values()]
 [[nodiscard]] std::uint64_t of_values( std::span< const std::uint32_t > x )
  const {
  return( p_h->state_of( [ & ]( std::uint32_t v ) { return( x[ v ] ); } ) );
  }

 /// the hierarchy
 [[nodiscard]] const CartesianHierarchy & hierarchy( void ) const noexcept {
  return( *p_h );
  }

 private:

 const D * p_d;                                      ///< the domain
 std::shared_ptr< const CartesianHierarchy > p_h;    ///< the hierarchy

 };  // end( class( CartesianMap ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- THE REFINEMENT -----------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// the operators of a FactoredDomain as the refinement reads them
 struct CartesianTask {
  /// the condition of an operator on a variable: the value asked, or -1,
  /// and the value given, or -1 if the variable is not changed
  struct Cond {
   std::int32_t var;
   std::int32_t pre;
   std::int32_t post;
   };

  std::size_t n = 0;                              ///< the variables
  std::vector< std::uint32_t > range;             ///< | D_v |
  std::vector< std::vector< Cond > > cond;        ///< by operator, by var
  std::vector< std::vector< FactoredFact > > pre; ///< the preconditions
  std::vector< std::vector< FactoredFact > > eff; ///< the effects
  std::vector< std::int64_t > cost;               ///< by operator
  std::vector< std::uint32_t > init;              ///< the initial values
  /// the goal: the variables of a condition and their values
  std::vector< std::pair< std::uint32_t ,
                          std::vector< std::uint32_t > > > goal;
  std::vector< std::vector< char > > goal_mask;   ///< by goal variable
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the task of d with the goal g and the costs c
 template< FactoredDomain D >
 CartesianTask cartesian_task( const D & d , const CartesianGoal & g ,
                               std::span< const std::int64_t > c ,
                               const char * who ) {
  if( has_conditional_effects( d ) )
   throw( std::invalid_argument( std::string( who ) +
                                 ": conditional effects" ) );
  CartesianTask t;
  t.n = d.num_variables();
  const std::size_t no = d.num_operators();
  if( c.size() != no )
   throw( std::invalid_argument( std::string( who ) +
                                 ": one cost per operator" ) );
  if( g.values.size() != t.n )
   throw( std::invalid_argument( std::string( who ) +
                                 ": one goal set per variable" ) );
  t.range.resize( t.n );
  for( std::uint32_t v = 0 ; v < t.n ; ++v ) {
   t.range[ v ] = std::uint32_t( d.range( v ) );
   if( t.range[ v ] == 0 )
    throw( std::invalid_argument( std::string( who ) +
                                  ": an empty range" ) );
   }
  t.cost.assign( c.begin() , c.end() );
  for( std::int64_t x : t.cost )
   if( x < 0 )
    throw( std::invalid_argument( std::string( who ) +
                                  ": a negative cost" ) );
  t.cond.resize( no );
  t.pre.resize( no );
  t.eff.resize( no );
  std::vector< std::int32_t > pre( t.n , -1 ) , post( t.n , -1 );
  std::vector< std::uint32_t > used;
  for( std::uint32_t o = 0 ; o < no ; ++o ) {
   used.clear();
   for_each_pre( d , o , [ & ]( std::uint32_t v , std::uint32_t x ) {
    if( ( v >= t.n ) || ( x >= t.range[ v ] ) )
     throw( std::invalid_argument( std::string( who ) +
                                   ": a precondition out of range" ) );
    if( ( pre[ v ] < 0 ) && ( post[ v ] < 0 ) )
     used.push_back( v );
    pre[ v ] = std::int32_t( x );
    t.pre[ o ].push_back( { v , x } );
    } );
   for_each_eff( d , o , [ & ]( std::uint32_t v , std::uint32_t x ) {
    if( ( v >= t.n ) || ( x >= t.range[ v ] ) )
     throw( std::invalid_argument( std::string( who ) +
                                   ": an effect out of range" ) );
    if( ( pre[ v ] < 0 ) && ( post[ v ] < 0 ) )
     used.push_back( v );
    post[ v ] = std::int32_t( x );
    t.eff[ o ].push_back( { v , x } );
    } );
   std::sort( used.begin() , used.end() );
   for( std::uint32_t v : used ) {
    t.cond[ o ].push_back( { std::int32_t( v ) , pre[ v ] , post[ v ] } );
    pre[ v ] = post[ v ] = -1;
    }
   }
  t.init = factored_values( d , d.initial_state() );
  for( std::uint32_t v = 0 ; v < t.n ; ++v ) {
   if( g.values[ v ].empty() )
    continue;
   std::vector< char > m( t.range[ v ] , 0 );
   for( std::uint32_t x : g.values[ v ] ) {
    if( x >= t.range[ v ] )
     throw( std::invalid_argument( std::string( who ) +
                                   ": a goal value out of range" ) );
    m[ x ] = 1;
    }
   std::vector< std::uint32_t > vals;
   for( std::uint32_t x = 0 ; x < t.range[ v ] ; ++x )
    if( m[ x ] )
     vals.push_back( x );
   t.goal.emplace_back( v , std::move( vals ) );
   t.goal_mask.push_back( std::move( m ) );
   }
  return( t );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the transition system of a Cartesian abstraction under refinement,
 /// with its refinement hierarchy
 class CartesianRefiner {

  public:

  /// a transition, from or to the other abstract state
  struct Arc {
   std::int32_t op;
   std::int32_t other;
   };

  /// a min-queue of the pairs ( cost , abstract state )
  using Queue = std::priority_queue<
   std::pair< std::int64_t , std::int32_t > ,
   std::vector< std::pair< std::int64_t , std::int32_t > > ,
   std::greater<> >;

  explicit CartesianRefiner( const CartesianTask & task ) : t( task ) {
   offset.resize( t.n );
   std::size_t f = 0;
   for( std::size_t v = 0 ; v < t.n ; ++v ) {
    offset[ v ] = f;
    f += t.range[ v ];
    }
   words = ( f + 63 ) / 64;
   // the single abstract state, with every operator as a self-loop
   bits.assign( words , 0 );
   for( std::size_t i = 0 ; i < f ; ++i )
    bits[ i / 64 ] |= std::uint64_t( 1 ) << ( i % 64 );
   out.resize( 1 );
   in.resize( 1 );
   loops.resize( 1 );
   for( std::size_t o = 0 ; o < t.cond.size() ; ++o )
    loops[ 0 ].push_back( std::int32_t( o ) );
   num_loops = t.cond.size();
   h.node.push_back( { -1 , 0 , 0 , 0 } );
   leaf.push_back( 0 );
   }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

  [[nodiscard]] std::int32_t states( void ) const {
   return( std::int32_t( out.size() ) );
   }

  /// the bytes of the system and of the hierarchy
  [[nodiscard]] std::size_t bytes( void ) const {
   return( bits.size() * sizeof( std::uint64_t ) +
           2 * arcs * sizeof( Arc ) + num_loops * sizeof( std::int32_t ) +
           out.size() * ( 3 * sizeof( std::vector< Arc > ) +
                          sizeof( std::int32_t ) ) +
           h.node.size() * sizeof( CartesianHierarchy::Node ) +
           h.split.size() );
   }

  [[nodiscard]] bool has( std::int32_t a , std::size_t v ,
                          std::uint32_t d ) const {
   const std::size_t i = offset[ v ] + d;
   return( ( bits[ std::size_t( a ) * words + i / 64 ] >> ( i % 64 ) ) & 1 );
   }

  void set( std::int32_t a , std::size_t v , std::uint32_t d , bool x ) {
   const std::size_t i = offset[ v ] + d;
   auto & w = bits[ std::size_t( a ) * words + i / 64 ];
   const auto m = std::uint64_t( 1 ) << ( i % 64 );
   w = x ? ( w | m ) : ( w & ~m );
   }

  [[nodiscard]] std::uint32_t count( std::int32_t a , std::size_t v ) const {
   std::uint32_t k = 0;
   for( std::uint32_t d = 0 ; d < t.range[ v ] ; ++d )
    k += has( a , v , d );
   return( k );
   }

  [[nodiscard]] bool is_goal( std::int32_t a ) const {
   for( const auto & [ v , vals ] : t.goal ) {
    bool any = false;
    for( std::uint32_t x : vals )
     if( has( a , v , x ) ) {
      any = true;
      break;
      }
    if( ! any )
     return( false );
    }
   return( true );
   }

  /// the abstract state of the values s
  [[nodiscard]] std::int32_t state_of( std::span< const std::uint32_t > s )
   const {
   return( std::int32_t( h.state_of( [ & ]( std::uint32_t v ) {
    return( s[ v ] );
    } ) ) );
   }

  /// true if, as far as the variable v is concerned, o leads from a state
  /// of a to one of b
  [[nodiscard]] bool allows( std::int32_t o , std::size_t v , std::int32_t a ,
                             std::int32_t b ) const {
   for( const auto & x : t.cond[ std::size_t( o ) ] )
    if( std::size_t( x.var ) == v ) {
     if( ( x.pre >= 0 ) && ! has( a , v , std::uint32_t( x.pre ) ) )
      return( false );
     return( has( b , v , std::uint32_t( x.post >= 0 ? x.post : x.pre ) ) );
     }
   for( std::uint32_t d = 0 ; d < t.range[ v ] ; ++d )
    if( has( a , v , d ) && has( b , v , d ) )
     return( true );
   return( false );
   }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
  /// splits a on v: the values in wanted go to a new abstract state

  void refine( std::int32_t a , std::size_t v ,
               const std::vector< char > & wanted ) {
   const std::int32_t b = states();
   bits.resize( bits.size() + words );
   std::copy_n( bits.begin() + std::ptrdiff_t( std::size_t( a ) * words ) ,
                words , bits.begin() + std::ptrdiff_t( std::size_t( b ) *
                                                       words ) );
   for( std::uint32_t d = 0 ; d < t.range[ v ] ; ++d ) {
    const bool x = has( a , v , d );
    set( b , v , d , x && wanted[ d ] );
    set( a , v , d , x && ! wanted[ d ] );
    }
   out.emplace_back();
   in.emplace_back();
   loops.emplace_back();
   mark.resize( out.size() , 0 );

   // the hierarchy: the leaf of a becomes the node of the split
   const auto k = std::size_t( leaf[ std::size_t( a ) ] );
   h.node[ k ].var = std::int32_t( v );
   h.node[ k ].first = std::int32_t( h.split.size() );
   for( std::uint32_t d = 0 ; d < t.range[ v ] ; ++d )
    h.split.push_back( wanted[ d ] );
   for( std::int32_t x : { a , b } ) {
    ( x == a ? h.node[ k ].left : h.node[ k ].right ) =
     std::int32_t( h.node.size() );
    leaf.resize( out.size() );
    leaf[ std::size_t( x ) ] = std::int32_t( h.node.size() );
    h.node.push_back( { -1 , 0 , x , 0 } );
    }

   // the transitions
   auto old_in = std::move( in[ std::size_t( a ) ] );
   auto old_out = std::move( out[ std::size_t( a ) ] );
   auto old_loops = std::move( loops[ std::size_t( a ) ] );
   in[ std::size_t( a ) ].clear();
   out[ std::size_t( a ) ].clear();
   loops[ std::size_t( a ) ].clear();
   arcs -= old_in.size() + old_out.size();
   num_loops -= old_loops.size();
   const auto drop = [ & ]( std::vector< Arc > & l ) {
    std::erase_if( l , [ & ]( const Arc & x ) { return( x.other == a ); } );
    };
   const auto add = [ & ]( std::int32_t x , std::int32_t o ,
                           std::int32_t y ) {
    out[ std::size_t( x ) ].push_back( { o , y } );
    in[ std::size_t( y ) ].push_back( { o , x } );
    ++arcs;
    };
   ++stamp;
   for( const auto & x : old_in )
    if( mark[ std::size_t( x.other ) ] != stamp ) {
     mark[ std::size_t( x.other ) ] = stamp;
     drop( out[ std::size_t( x.other ) ] );
     }
   for( const auto & x : old_in )
    for( std::int32_t y : { a , b } )
     if( allows( x.op , v , x.other , y ) )
      add( x.other , x.op , y );
   ++stamp;
   for( const auto & x : old_out )
    if( mark[ std::size_t( x.other ) ] != stamp ) {
     mark[ std::size_t( x.other ) ] = stamp;
     drop( in[ std::size_t( x.other ) ] );
     }
   for( const auto & x : old_out )
    for( std::int32_t y : { a , b } )
     if( allows( x.op , v , y , x.other ) )
      add( y , x.op , x.other );
   for( std::int32_t o : old_loops )
    for( std::int32_t x : { a , b } )
     for( std::int32_t y : { a , b } )
      if( allows( o , v , x , y ) ) {
       if( x == y ) {
        loops[ std::size_t( x ) ].push_back( o );
        ++num_loops;
        }
       else
        add( x , o , y );
       }
   }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
  /// an optimal abstract plan from a, as the pairs ( operator , abstract
  /// state reached ), by A* with the consistent heuristic hv; false if a
  /// reaches no abstract goal

  bool plan( std::int32_t a , const std::vector< std::int64_t > & hv ,
             std::vector< Arc > & p ) const {
   if( hv[ std::size_t( a ) ] >= cp_infinity )
    return( false );
   std::vector< std::int64_t > d( out.size() , cp_infinity );
   std::vector< std::int32_t > op( out.size() , -1 ) ,
                               from( out.size() , -1 );
   Queue q;
   d[ std::size_t( a ) ] = 0;
   q.emplace( hv[ std::size_t( a ) ] , a );
   while( ! q.empty() ) {
    const auto [ fx , x ] = q.top();
    q.pop();
    const std::int64_t dx = d[ std::size_t( x ) ];
    if( fx > dx + hv[ std::size_t( x ) ] )
     continue;
    if( is_goal( x ) ) {
     p.clear();
     for( std::int32_t y = x ; y != a ; y = from[ std::size_t( y ) ] )
      p.push_back( { op[ std::size_t( y ) ] , y } );
     std::reverse( p.begin() , p.end() );
     return( true );
     }
    for( const auto & e : out[ std::size_t( x ) ] ) {
     const std::int64_t c = t.cost[ std::size_t( e.op ) ];
     if( c >= cp_infinity )
      continue;
     const std::int64_t dy = dx + c;
     const std::int64_t hy = hv[ std::size_t( e.other ) ];
     if( ( hy < cp_infinity ) && ( dy < d[ std::size_t( e.other ) ] ) ) {
      d[ std::size_t( e.other ) ] = dy;
      op[ std::size_t( e.other ) ] = e.op;
      from[ std::size_t( e.other ) ] = x;
      q.emplace( dy + hy , e.other );
      }
     }
    }
   return( false );
   }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
  /// the distances of the abstract states to the abstract goals

  [[nodiscard]] std::vector< std::int64_t > goal_distances( void ) const {
   std::vector< std::int64_t > d( out.size() , cp_infinity );
   Queue q;
   for( std::int32_t x = 0 ; x < states() ; ++x )
    if( is_goal( x ) ) {
     d[ std::size_t( x ) ] = 0;
     q.emplace( 0 , x );
     }
   while( ! q.empty() ) {
    const auto [ dx , x ] = q.top();
    q.pop();
    if( dx > d[ std::size_t( x ) ] )
     continue;
    for( const auto & e : in[ std::size_t( x ) ] ) {
     const std::int64_t c = t.cost[ std::size_t( e.op ) ];
     if( c >= cp_infinity )
      continue;
     if( dx + c < d[ std::size_t( e.other ) ] ) {
      d[ std::size_t( e.other ) ] = dx + c;
      q.emplace( dx + c , e.other );
      }
     }
    }
   return( d );
   }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
  /// one step of the refinement: traces the abstract plan p from the
  /// initial state and splits on its first flaw; returns the abstract state
  /// split, or -1 if p is a concrete plan

  std::int32_t split_flaw( const std::vector< Arc > & p ) {
   std::vector< std::uint32_t > s = t.init;
   std::int32_t a = state_of( s );
   // the variable of the candidates ( v , wanted ) whose abstract domain is
   // the smallest fraction of its domain, the least index on a tie
   std::vector< std::pair< std::size_t , std::vector< char > > > cand;
   const auto split_best = [ & ]( void ) {
    std::size_t best = 0;
    for( std::size_t i = 1 ; i < cand.size() ; ++i ) {
     const std::size_t u = cand[ i ].first , w = cand[ best ].first;
     const std::uint64_t lu = std::uint64_t( count( a , u ) ) * t.range[ w ] ,
                         lw = std::uint64_t( count( a , w ) ) * t.range[ u ];
     if( ( lu < lw ) || ( ( lu == lw ) && ( u < w ) ) )
      best = i;
     }
    refine( a , cand[ best ].first , cand[ best ].second );
    return( a );
    };
   const auto only = [ & ]( std::size_t v , std::uint32_t d ) {
    std::vector< char > w( t.range[ v ] , 0 );
    w[ d ] = 1;
    return( w );
    };
   for( const auto & [ o , b ] : p ) {
    for( const auto & f : t.pre[ std::size_t( o ) ] )    // precondition
     if( s[ f.var ] != f.value )
      cand.emplace_back( f.var , only( f.var , f.value ) );
    if( ! cand.empty() )
     return( split_best() );
    std::vector< std::uint32_t > next = s;
    for( const auto & e : t.eff[ std::size_t( o ) ] )
     next[ e.var ] = e.value;
    for( std::size_t v = 0 ; v < t.n ; ++v )              // deviation
     if( ! has( b , v , next[ v ] ) ) {
      std::vector< char > w( t.range[ v ] );
      for( std::uint32_t d = 0 ; d < t.range[ v ] ; ++d )
       w[ d ] = has( a , v , d ) && has( b , v , d );
      cand.emplace_back( v , std::move( w ) );
      }
    if( ! cand.empty() )
     return( split_best() );
    s = std::move( next );
    a = b;
    }
   for( std::size_t i = 0 ; i < t.goal.size() ; ++i ) {  // goal
    const std::uint32_t v = t.goal[ i ].first;
    if( ! t.goal_mask[ i ][ s[ v ] ] )
     cand.emplace_back( v , t.goal_mask[ i ] );
    }
   return( cand.empty() ? -1 : split_best() );
   }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

  const CartesianTask & t;                        ///< the task
  std::vector< std::size_t > offset;              ///< the first bit of v
  std::size_t words = 0;                          ///< the words of a state
  std::vector< std::uint64_t > bits;              ///< the values of each a
  std::vector< std::vector< Arc > > out;          ///< the transitions out
  std::vector< std::vector< Arc > > in;           ///< the transitions in
  std::vector< std::vector< std::int32_t > > loops;  ///< the self-loops
  std::size_t arcs = 0;                           ///< the transitions
  std::size_t num_loops = 0;                      ///< the self-loops
  std::vector< int > mark;                        ///< the stamps of a scan
  int stamp = 0;                                  ///< the current one
  CartesianHierarchy h;                           ///< the hierarchy
  std::vector< std::int32_t > leaf;               ///< the leaf of each a

  };  // end( class( CartesianRefiner ) )

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS CartesianAbstraction ----------------------*/
/*--------------------------------------------------------------------------*/
/// the Cartesian abstraction of a FactoredDomain refined by counterexamples
/** The abstraction starts from the single abstract state of all the states
 * and is refined by CEGAR [see Seipp and Helmert, JAIR 2018]: an optimal
 * abstract plan from the abstract state of the initial state, found by A*
 * with the goal distances of an earlier abstraction (computed again when
 * the states have grown by a quarter), is traced on the domain from the
 * initial state, and its first flaw splits one abstract state in two along
 * one variable. The flaw is (i) an operator of the plan whose precondition
 * \f$ v = p \f$ fails in the current state s, and the abstract state of s
 * is split into \f$ \{ p \} \f$ and the other values of v, (ii) a state
 * o( s ) out of the next abstract state b, on a variable v that o does not
 * change, and the abstract state a of s is split into \f$ A_v \cap B_v \f$
 * and the others, or (iii) a last state whose value of v is not in
 * \f$ G_v \f$, and its abstract state is split into \f$ G_v \f$ and the
 * others. Of the variables that offer a flaw of the same step, the one
 * whose abstract domain is the smallest fraction of its domain is chosen,
 * the least index on a tie. The refinement stops when the plan traced is
 * concrete (exact_init()), when the initial state reaches no abstract goal,
 * or at a limit of the CartesianLimits.
 *
 * The costs are one per operator, \f$ \geq 0 \f$, or cp_infinity for an
 * operator that is not used, which must label no move on a path from a
 * solvable state to a goal (as the costs left by a saturated cost
 * partitioning [see CostPartitioning.h]) for the distances to stay
 * admissible; the goal distances under them are distances(), cp_infinity
 * for the abstract states that reach no abstract goal by the operators
 * used, and dead_ends() are those that reach none by any operator: they
 * are dead ends of the domain whatever the costs.
 *
 * The abstraction is exported as an ExplicitAbstraction (or as a
 * LabelledTransitions), whose labels are the operators and whose map is a
 * CartesianMap: an operator whose transitions are all self-loops is
 * irrelevant, one with no transition is listed with none. Its tables then
 * enter a CostPartitionStore, and saturated_costs() and
 * saturated_partition() of CostPartitioning.h work on it unchanged. The
 * object refers to d, which must outlive it and its maps. */

template< FactoredDomain D >
class CartesianAbstraction {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 using state_type = typename D::state_type;           ///< the states
 /// a transition a --label--> b
 using Transition = typename ExplicitAbstraction< state_type >::Transition;

/*------------------------------ CONSTRUCTORS ------------------------------*/
 //! [heuristics-sig-cartesian]
 /// the abstraction of d refined towards the goal of d under the costs of
 /// d, within the limits

 explicit CartesianAbstraction( const D & d ,
                                const CartesianLimits & limits = {} )
  : CartesianAbstraction( d , CartesianGoal::of_domain( d ) ,
                          own_costs( d ) , limits ) {}

 /// the abstraction of d refined towards the goal g under the costs cost,
 /// one per operator, within the limits
 /** Throws std::invalid_argument if d has conditional effects, if cost has
  * not one entry \f$ \geq 0 \f$ per operator, or if g has not one set per
  * variable with values in range. */

 CartesianAbstraction( const D & d , const CartesianGoal & g ,
                       std::span< const std::int64_t > cost ,
                       const CartesianLimits & limits = {} )
 //! [heuristics-sig-cartesian]
  : p_d( &d ) {
  const detail::CartesianTask t = detail::cartesian_task(
                                   d , g , cost , "CartesianAbstraction" );
  build( t , limits );
  }

/*---------------------------- THE ABSTRACTION -----------------------------*/
 /// the number of the abstract states

 [[nodiscard]] std::uint64_t size( void ) const noexcept {
  return( v_dist.size() );
  }

 /// the number of the transitions between distinct abstract states at the
 /// end of the refinement

 [[nodiscard]] std::size_t num_transitions( void ) const noexcept {
  return( f_transitions );
  }

 /// the bytes of the transition system and of the hierarchy at the end of
 /// the refinement [see CartesianLimits::max_bytes]

 [[nodiscard]] std::size_t bytes( void ) const noexcept { return( f_bytes ); }

 /// true if the refinement found a concrete plan, whence the distance of
 /// the initial state is its optimal cost (for the goal and the costs of
 /// the refinement)

 [[nodiscard]] bool exact_init( void ) const noexcept { return( f_exact ); }

 /// the goal distances under the costs of the refinement
 [[nodiscard]] const std::vector< std::int64_t > & distances( void ) const
  noexcept { return( v_dist ); }

 /// the abstract states that reach no abstract goal by any operator: dead
 /// ends of d for every cost function

 [[nodiscard]] const std::vector< char > & dead_ends( void ) const noexcept {
  return( v_dead );
  }

 /// the hierarchy, shared with the maps

 [[nodiscard]] const std::shared_ptr< const CartesianHierarchy > &
  hierarchy( void ) const noexcept { return( p_h ); }

 /// the map from the states of d to the abstract states

 [[nodiscard]] CartesianMap< D > map( void ) const {
  return( CartesianMap< D >( *p_d , p_h ) );
  }

 /// the abstract state of s

 [[nodiscard]] std::uint64_t abstract_state( const state_type & s ) const {
  return( map()( s ) );
  }

 /// the goal distance of the abstract state of s, cp_infinity if it reaches
 /// no abstract goal

 [[nodiscard]] std::int64_t operator()( const state_type & s ) const {
  return( v_dist[ std::size_t( abstract_state( s ) ) ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the costs that keep the goal distances, one per operator: the largest
 /// \f$ h( a ) - h( b ) \f$, and at least 0, over the transitions
 /// \f$ a \xrightarrow{o} b \f$ between distinct states of finite
 /// distance (Seipp and Helmert, ICAPS 2014); at most the costs of the
 /// refinement

 [[nodiscard]] const std::vector< std::int64_t > & saturated_costs( void )
  const noexcept { return( v_saturated ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the abstraction as an ExplicitAbstraction, whose map is map()
 /** Throws std::logic_error if the transitions were not kept [see
  * CartesianLimits::keep_transitions] or were released. */

 [[nodiscard]] ExplicitAbstraction< state_type > explicit_abstraction( void )
  const {
  check_kept();
  std::vector< std::uint32_t > goals , irrelevant;
  for( std::uint32_t a = 0 ; a < v_goal.size() ; ++a )
   if( v_goal[ a ] )
    goals.push_back( a );
  for( std::uint32_t l = 0 ; l < v_loop_only.size() ; ++l )
   if( v_loop_only[ l ] )
    irrelevant.push_back( l );
  return( ExplicitAbstraction< state_type >(
           std::uint32_t( size() ) , std::move( goals ) , v_tr ,
           std::uint32_t( v_loop_only.size() ) , irrelevant ,
           typename ExplicitAbstraction< state_type >::map_type( map() ) ) );
  }

 /// the abstraction as a LabelledTransitions, init the abstract state of
 /// the initial state of d
 /** Throws std::logic_error as explicit_abstraction(). */

 [[nodiscard]] LabelledTransitions labelled_transitions( void ) const {
  check_kept();
  LabelledTransitions x;
  x.n = int( size() );
  x.init = int( abstract_state( p_d->initial_state() ) );
  x.goal = v_goal;
  x.tr.resize( v_loop_only.size() );
  x.irrelevant = v_loop_only;
  for( const Transition & e : v_tr )
   x.tr[ e.label ].emplace_back( int( e.a ) , int( e.b ) );
  return( x );
  }

 /// frees the transitions, keeping the distances and the map

 void release_transitions( void ) {
  v_tr = std::vector< Transition >();
  f_kept = false;
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 static std::vector< std::int64_t > own_costs( const D & d ) {
  std::vector< std::int64_t > c( d.num_operators() );
  for( std::uint32_t o = 0 ; o < c.size() ; ++o )
   c[ o ] = std::int64_t( d.operator_cost( o ) );
  return( c );
  }

 void check_kept( void ) const {
  if( ! f_kept )
   throw( std::logic_error( "CartesianAbstraction: no transitions kept" ) );
  }

 void build( const detail::CartesianTask & t ,
             const CartesianLimits & limits ) {
  using Clock = std::chrono::steady_clock;
  const auto start = Clock::now();
  detail::CartesianRefiner r( t );
  std::vector< detail::CartesianRefiner::Arc > p;
  // the goal distances of an earlier abstraction, the new state of a split
  // taking those of the old one: a split only removes transitions and
  // abstract goals, whence they stay admissible and consistent
  std::vector< std::int64_t > h = r.goal_distances();
  std::size_t fresh = 1;
  for( ; ; ) {
   if( ( std::size_t( r.states() ) >= limits.max_states ) ||
       ( r.arcs >= limits.max_transitions ) ||
       ( ( limits.max_bytes > 0 ) && ( r.bytes() >= limits.max_bytes ) ) ||
       ( ( limits.max_time > 0 ) && ( std::chrono::duration< double >(
            Clock::now() - start ).count() >= limits.max_time ) ) )
    break;
   if( std::size_t( r.states() ) * 4 >= fresh * 5 ) {
    h = r.goal_distances();
    fresh = std::size_t( r.states() );
    }
   if( ! r.plan( r.state_of( t.init ) , h , p ) )
    break;                               // the initial state is a dead end
   const std::int32_t a = r.split_flaw( p );
   if( a < 0 ) {
    f_exact = true;
    break;
    }
   h.push_back( h[ std::size_t( a ) ] );
   }

  const std::size_t n = std::size_t( r.states() ) , no = t.cond.size();
  v_dist = r.goal_distances();
  v_saturated.assign( no , 0 );
  for( std::size_t a = 0 ; a < n ; ++a )
   if( v_dist[ a ] < cp_infinity )
    for( const auto & e : r.out[ a ] )
     if( v_dist[ std::size_t( e.other ) ] < cp_infinity )
      v_saturated[ std::size_t( e.op ) ] = std::max(
       v_saturated[ std::size_t( e.op ) ] ,
       v_dist[ a ] - v_dist[ std::size_t( e.other ) ] );
  // the goals and the dead ends, by any operator
  v_goal.assign( n , 0 );
  v_dead.assign( n , 1 );
  std::vector< std::int32_t > stack;
  for( std::size_t a = 0 ; a < n ; ++a )
   if( r.is_goal( std::int32_t( a ) ) ) {
    v_goal[ a ] = 1;
    v_dead[ a ] = 0;
    stack.push_back( std::int32_t( a ) );
    }
  while( ! stack.empty() ) {
   const std::int32_t b = stack.back();
   stack.pop_back();
   for( const auto & e : r.in[ std::size_t( b ) ] )
    if( v_dead[ std::size_t( e.other ) ] ) {
     v_dead[ std::size_t( e.other ) ] = 0;
     stack.push_back( e.other );
     }
   }
  f_transitions = r.arcs;
  f_bytes = r.bytes();
  f_kept = limits.keep_transitions;
  if( f_kept ) {
   std::vector< char > moves( no , 0 ) , loop( no , 0 );
   v_tr.reserve( r.arcs );
   for( std::size_t a = 0 ; a < n ; ++a ) {
    for( const auto & e : r.out[ a ] ) {
     v_tr.push_back( { std::uint32_t( a ) , std::uint32_t( e.op ) ,
                       std::uint32_t( e.other ) } );
     moves[ std::size_t( e.op ) ] = 1;
     }
    for( std::int32_t o : r.loops[ a ] )
     loop[ std::size_t( o ) ] = 1;
    }
   v_loop_only.assign( no , 0 );
   for( std::size_t o = 0 ; o < no ; ++o )
    v_loop_only[ o ] = loop[ o ] && ! moves[ o ];
   }
  p_h = std::make_shared< const CartesianHierarchy >( std::move( r.h ) );
  }

 const D * p_d;                                  ///< the domain
 std::shared_ptr< const CartesianHierarchy > p_h; ///< the hierarchy
 std::vector< std::int64_t > v_dist;             ///< the goal distances
 std::vector< std::int64_t > v_saturated;        ///< the saturated costs
 std::vector< char > v_goal;                     ///< the abstract goals
 std::vector< char > v_dead;                     ///< the dead ends
 std::vector< Transition > v_tr;                 ///< the transitions
 std::vector< char > v_loop_only;                ///< by operator
 std::size_t f_transitions = 0;                  ///< the transitions
 std::size_t f_bytes = 0;                        ///< the bytes
 bool f_exact = false;                           ///< the plan is concrete
 bool f_kept = false;                            ///< v_tr is there

 };  // end( class( CartesianAbstraction ) )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the Cartesian abstractions of the goals, in their order, under saturated
/// cost partitioning
/** The abstraction i is refined towards goals[ i ] under the costs
 * \f$ c_i \f$, \f$ c_1 = \f$ cost, and \f$ c_{i+1} = c_i - \sigma_i \f$
 * with \f$ \sigma_i \f$ its saturated_costs() [see Seipp and Helmert,
 * ICAPS 2014, and JAIR 2018]: the sum of their distances is admissible and
 * consistent, and the tables cp_table( distances() ) of all of them are an
 * order of a CostPartitionStore over their maps. The limits on the
 * abstract states, on the bytes and on the time are on the total, each
 * abstraction getting what is left divided by the number of those still to
 * be built (at least one state); the limit on the transitions holds for
 * each one. The construction stops after an abstraction in which the
 * initial state is a dead end. Throws as CartesianAbstraction. */

template< FactoredDomain D >
[[nodiscard]] std::vector< CartesianAbstraction< D > > additive_cartesian(
 const D & d , std::span< const CartesianGoal > goals ,
 std::span< const std::int64_t > cost , const CartesianLimits & limits = {} )
{
 using Clock = std::chrono::steady_clock;
 const auto start = Clock::now();
 std::vector< std::int64_t > c( cost.begin() , cost.end() );
 const std::size_t k = goals.size();
 std::size_t states = limits.max_states , bytes = limits.max_bytes;
 std::vector< CartesianAbstraction< D > > v;
 v.reserve( k );
 const auto init = d.initial_state();
 for( std::size_t i = 0 ; i < k ; ++i ) {
  auto l = limits;
  l.max_states = std::max< std::size_t >( 1 , states / ( k - i ) );
  if( limits.max_bytes > 0 )
   l.max_bytes = std::max< std::size_t >( 1 , bytes / ( k - i ) );
  if( limits.max_time > 0 ) {
   const double left = limits.max_time - std::chrono::duration< double >(
                                          Clock::now() - start ).count();
   l.max_time = std::max( left , 1e-9 ) / double( k - i );
   }
  v.emplace_back( d , goals[ i ] , std::span< const std::int64_t >( c ) ,
                  l );
  const auto & a = v.back();
  states -= std::min< std::size_t >( states , a.size() );
  bytes -= std::min( bytes , a.bytes() );
  for( std::size_t o = 0 ; o < c.size() ; ++o )
   if( c[ o ] < cp_infinity )
    c[ o ] -= a.saturated_costs()[ o ];
  if( a( init ) >= cp_infinity )
   break;
  }
 return( v );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_CartesianAbstraction */

/*--------------------------------------------------------------------------*/
/*-------------------- End File CartesianAbstraction.h ---------------------*/
/*--------------------------------------------------------------------------*/
