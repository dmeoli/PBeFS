/*--------------------------------------------------------------------------*/
/*------------------------ File CostPartitioning.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the cost partitionings over abstractions of any Domain
 * whose abstractions are explicit transition systems with labelled
 * transitions: the concepts LabelledSpace and Abstraction, the class
 * ExplicitAbstraction, the goal distances of an abstraction under a cost
 * function with general costs, its saturated cost function, the saturated
 * cost partitioning of an order, the greedy and the random orders, the
 * projections of a FactoredDomain, with its conditional effects if any,
 * and their maps (ProjectionMap, ProjectionMaps), the interesting
 * patterns of a FactoredDomain, the store CostPartitionStore of the
 * tables of many orders, the random walks that draw the sample states,
 * DiverseOrders, which adds to a store only the orders that raise its
 * value on some sample state, the search of such orders by hill climbing
 * (hill_climb_order(), diversify()), and the Domain CostPartitionDomain,
 * which searches with their maximum.
 *
 * An abstraction \f$ \alpha \f$ of a Domain maps each state s to an
 * abstract state \f$ \alpha( s ) \in [ 0 , N ) \f$; each move of the
 * Domain has a label \f$ l \in [ 0 , L ) \f$ (e.g., the index of the
 * operator of a factored Domain [see FactoredDomain.h]), and the move from
 * s to t of label l gives the abstract transition
 * \f$ \alpha( s ) \xrightarrow{l} \alpha( t ) \f$, a self-loop if
 * \f$ \alpha( s ) = \alpha( t ) \f$. Under a cost function
 * \f$ c : [ 0 , L ) \to \mathbb{Z} \cup \{ \pm\infty \} \f$, the goal
 * distance \f$ h^c_\alpha( a ) \f$ is the least cost of an abstract path
 * from a to an abstract goal, \f$ +\infty \f$ if there is none and
 * \f$ -\infty \f$ if a path reaches a cycle of negative cost on the way to
 * a goal; \f$ h^c_\alpha( \alpha( s ) ) \f$ is at most the cost under c of
 * any path of the Domain from s to a goal. The saturated cost function of
 * \f$ \alpha \f$ is
 *
 * \f[
 *   \mathrm{scf}( l ) = \max \{ h( a ) - h( b ) :
 *     a \xrightarrow{l} b , \; h( a ) , h( b ) \text{ finite} \} ,
 * \f]
 *
 * \f$ -\infty \f$ if no transition counts, with \f$ h = h^c_\alpha \f$
 * (Seipp, Keller and Helmert, JAIR 2020): the least costs that keep
 * \f$ h \f$ on the states whose distance is finite. The saturated cost
 * partitioning of an order \f$ \alpha_1 , \ldots , \alpha_n \f$ gives each
 * abstraction what is left by those before it:
 *
 * \code{.unparsed}
 *  1  function SCP(α_1, ..., α_n, c)
 *  2     r ← c
 *  3     for i = 1, ..., n do
 *  4        h_i ← goal distances of α_i under r
 *  5        s_i ← saturated cost function of α_i and h_i
 *  6        r ← r − s_i                ▷ +∞ where s_i = −∞
 *  7     return h_1, ..., h_n
 * \endcode
 *
 * and the heuristic of an order is \f$ \sum_i h_i( \alpha_i( s ) ) \f$,
 * that of a store the maximum over its orders. Since \f$ s_i \leq r \f$,
 * the costs left stay \f$ \geq 0 \f$ if c is, and every h_i is a search of
 * Dijkstra; an order computed elsewhere, e.g., from the duals of a linear
 * program (the general cost partitionings of Pommerening et al., AAAI
 * 2015), enters the store by CostPartitionStore::add_order(), with tables
 * of integers or of reals. The admissibility of both is proven in the
 * chapter "Pattern databases" of the manual.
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

#ifndef __PBeFS_CostPartitioning
 #define __PBeFS_CostPartitioning
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <array>

#include <atomic>

#include <bit>

#include <cmath>

#include <concepts>

#include <cstddef>

#include <cstdint>

#include <deque>

#include <functional>

#include <limits>

#include <memory>

#include <mutex>

#include <numeric>

#include <queue>

#include <random>

#include <set>

#include <span>

#include <stdexcept>

#include <string>

#include <unordered_map>

#include <utility>

#include <vector>

#include "PBeFS/astar/Domain.h"

#include "PBeFS/astar/FactoredDomain.h"

#include "PBeFS/astar/Node.h"

#include "PBeFS/astar/PermutationPDB.h"

#include "PBeFS/core/SearchUtils.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONSTANTS -------------------------------*/
/*--------------------------------------------------------------------------*/
/// the cost \f$ +\infty \f$ of a cost function and of a goal distance; its
/// opposite is \f$ -\infty \f$

inline constexpr std::int64_t cp_infinity =
 std::numeric_limits< std::int64_t >::max() / 4;

/// the entry of a table of an order for an abstract state that reaches no
/// goal

inline constexpr std::int32_t cp_dead_end =
 std::numeric_limits< std::int32_t >::max();

/// the entry of a table of an order for an abstract state whose goal
/// distance is \f$ -\infty \f$

inline constexpr std::int32_t cp_minus_infinity =
 std::numeric_limits< std::int32_t >::min();

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONCEPTS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// a callable accepting an abstract state, used only to state the
 /// concepts
 struct cp_state_sink {
  void operator()( std::uint64_t ) const noexcept {}
  };

 /// a callable accepting an abstract state and a label, used only to
 /// state the concepts
 struct cp_label_sink {
  void operator()( std::uint64_t , std::uint32_t ) const noexcept {}
  };

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/// an abstract space whose transitions are labelled
/** A type S is a LabelledSpace if it provides:
 *
 * - size(), the number N of the abstract states, which are
 *   \f$ [ 0 , N ) \f$, and num_labels(), the number L of the labels;
 *
 * - for_each_goal( f ), which calls f( a ) for each abstract goal a;
 *
 * - for_each_labelled_predecessor( b , f ), which calls f( a , l ) for each
 *   transition \f$ a \xrightarrow{l} b \f$, self-loops included, but those
 *   of the irrelevant labels;
 *
 * - is_irrelevant( l ), true if every transition of the label l is a
 *   self-loop and one of them is at a state that reaches a goal, so that
 *   its saturated cost is 0 under every cost function: the labels that
 *   change nothing of the abstraction, whose loops are not listed.
 *
 * All of them are const and may be called by many threads at once. */

//! [heuristics-sig-labelledspace]
template< class S >
concept LabelledSpace = requires( const S & s , std::uint64_t r ,
                                  std::uint32_t l ) {
 { s.size() } -> std::convertible_to< std::uint64_t >;
 { s.num_labels() } -> std::convertible_to< std::size_t >;
 { s.is_irrelevant( l ) } -> std::convertible_to< bool >;
 s.for_each_goal( detail::cp_state_sink{} );
 s.for_each_labelled_predecessor( r , detail::cp_label_sink{} );
 };
//! [heuristics-sig-labelledspace]

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a LabelledSpace that is the abstraction of the states of type State
/** abstract_state( s ) is \f$ \alpha( s ) \f$; each move of the Domain from
 * s to t of label l must be the transition \f$ \alpha( s ) \xrightarrow{l}
 * \alpha( t ) \f$ of the space, and each goal of the Domain must map to an
 * abstract goal. */

template< class A , class State >
concept Abstraction = LabelledSpace< A > &&
 requires( const A & a , const State & s ) {
  { a.abstract_state( s ) } -> std::convertible_to< std::uint64_t >;
  };

/*--------------------------------------------------------------------------*/
/*----------------------- STRUCT LabelledTransitions -----------------------*/
/*--------------------------------------------------------------------------*/
/// a transition system given by the list of the transitions of each label
/** The states are \f$ [ 0 , n ) \f$, init the initial one (-1 if none),
 * goal[ a ] tells whether a is a goal, tr[ l ] holds the transitions
 * ( a , b ) of the label l, and irrelevant[ l ] tells that l has a
 * self-loop at every state and nothing else (its transitions are then not
 * listed). This is the form of the transition systems that merge and
 * shrink combines; ExplicitAbstraction is the LabelledSpace of one. */

struct LabelledTransitions {
 int n = 0;                                          ///< the states
 int init = 0;                                       ///< the initial one
 std::vector< char > goal;                           ///< the goal states
 std::vector< std::vector< std::pair< int , int > > > tr;  ///< by label
 std::vector< char > irrelevant;                     ///< by label
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the distances of the states of x to its goal states under cost, a
/// cost \f$ \geq 0 \f$ for each label, by a search of Dijkstra backward;
/// std::numeric_limits< int >::max() for the states that reach none

[[nodiscard]] inline std::vector< int > goal_distances(
 const LabelledTransitions & x , const std::vector< int > & cost )
{
 using Item = std::pair< int , int >;
 std::priority_queue< Item , std::vector< Item > , std::greater< Item > > q;
 constexpr int dead = std::numeric_limits< int >::max();
 std::vector< std::vector< std::pair< int , int > > > pred(
                                                   std::size_t( x.n ) );
 for( std::size_t o = 0 ; o < x.tr.size() ; ++o )
  if( ! x.irrelevant[ o ] )
   for( const auto & [ a , b ] : x.tr[ o ] )
    if( a != b )
     pred[ std::size_t( b ) ].emplace_back( a , cost[ o ] );
 std::vector< int > d( std::size_t( x.n ) , dead );
 for( int s = 0 ; s < x.n ; ++s )
  if( x.goal[ std::size_t( s ) ] ) {
   d[ std::size_t( s ) ] = 0;
   q.emplace( 0 , s );
   }
 while( ! q.empty() ) {
  const auto [ c , s ] = q.top();
  q.pop();
  if( c > d[ std::size_t( s ) ] )
   continue;
  for( const auto & [ a , w ] : pred[ std::size_t( s ) ] )
   if( c + w < d[ std::size_t( a ) ] ) {
    d[ std::size_t( a ) ] = c + w;
    q.emplace( c + w , a );
    }
  }
 return( d );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS ExplicitAbstraction -----------------------*/
/*--------------------------------------------------------------------------*/
/// an Abstraction of the states of type State given by its transitions
/** The transitions are stored by their target, in compressed rows of
 * 8 bytes each; the map from the states of the Domain to the abstract
 * states is a callable. */

template< class State >
class ExplicitAbstraction {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 /// the map from the states of the Domain to the abstract states
 using map_type = std::function< std::uint64_t( const State & ) >;

 /// a transition a --label--> b
 struct Transition {
  std::uint32_t a;                     ///< the source
  std::uint32_t label;                 ///< the label
  std::uint32_t b;                     ///< the target
  };

/*------------------------------ CONSTRUCTORS ------------------------------*/
 /// the abstraction with n states, the goals, the transitions, the labels
 /// in [ 0 , labels ), those of irrelevant being irrelevant [see
 /// LabelledSpace], and the map
 /** Throws std::invalid_argument if a state or a label is out of range. */

 ExplicitAbstraction( std::uint32_t n , std::vector< std::uint32_t > goals ,
                      const std::vector< Transition > & transitions ,
                      std::uint32_t labels ,
                      const std::vector< std::uint32_t > & irrelevant ,
                      map_type map )
  : f_n( n ) , v_goals( std::move( goals ) ) ,
    v_irrelevant( labels , 0 ) , f_map( std::move( map ) ) {
  for( std::uint32_t g : v_goals )
   if( g >= n )
    throw( std::invalid_argument( "ExplicitAbstraction: bad goal" ) );
  for( std::uint32_t l : irrelevant ) {
   if( l >= labels )
    throw( std::invalid_argument( "ExplicitAbstraction: bad label" ) );
   v_irrelevant[ l ] = 1;
   }
  v_start.assign( std::size_t( n ) + 1 , 0 );
  for( const Transition & t : transitions ) {
   if( ( t.a >= n ) || ( t.b >= n ) || ( t.label >= labels ) )
    throw( std::invalid_argument( "ExplicitAbstraction: bad transition" ) );
   ++v_start[ t.b + 1 ];
   }
  std::partial_sum( v_start.begin() , v_start.end() , v_start.begin() );
  v_pred.resize( transitions.size() );
  std::vector< std::uint64_t > next( v_start.begin() , v_start.end() - 1 );
  for( const Transition & t : transitions )
   v_pred[ next[ t.b ]++ ] = { t.a , t.label };
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the abstraction of a transition system [see LabelledTransitions],
 /// with the map

 ExplicitAbstraction( const LabelledTransitions & x , map_type map )
  : ExplicitAbstraction( std::uint32_t( x.n ) , goals_of( x ) ,
                         transitions_of( x ) ,
                         std::uint32_t( x.tr.size() ) , irrelevant_of( x ) ,
                         std::move( map ) ) {}

/*------------------------ THE LABELLED SPACE ------------------------------*/

 [[nodiscard]] std::uint64_t size( void ) const noexcept { return( f_n ); }

 [[nodiscard]] std::size_t num_labels( void ) const noexcept {
  return( v_irrelevant.size() );
  }

 [[nodiscard]] bool is_irrelevant( std::uint32_t l ) const noexcept {
  return( v_irrelevant[ l ] != 0 );
  }

 template< class F >
 void for_each_goal( F && f ) const {
  for( std::uint32_t g : v_goals )
   f( std::uint64_t( g ) );
  }

 template< class F >
 void for_each_labelled_predecessor( std::uint64_t b , F && f ) const {
  for( std::uint64_t i = v_start[ b ] ; i < v_start[ b + 1 ] ; ++i )
   f( std::uint64_t( v_pred[ i ].first ) , v_pred[ i ].second );
  }

 [[nodiscard]] std::uint64_t abstract_state( const State & s ) const {
  return( f_map( s ) );
  }

 /// the map, which may be copied and kept after the abstraction is gone
 /// (e.g., once its tables are computed)

 [[nodiscard]] const map_type & map( void ) const noexcept {
  return( f_map );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 static std::vector< std::uint32_t > goals_of(
  const LabelledTransitions & x ) {
  std::vector< std::uint32_t > g;
  for( int a = 0 ; a < x.n ; ++a )
   if( x.goal[ std::size_t( a ) ] )
    g.push_back( std::uint32_t( a ) );
  return( g );
  }

 static std::vector< Transition > transitions_of(
  const LabelledTransitions & x ) {
  std::vector< Transition > t;
  for( std::size_t l = 0 ; l < x.tr.size() ; ++l )
   if( ! x.irrelevant[ l ] )
    for( const auto & [ a , b ] : x.tr[ l ] )
     t.push_back( { std::uint32_t( a ) , std::uint32_t( l ) ,
                    std::uint32_t( b ) } );
  return( t );
  }

 static std::vector< std::uint32_t > irrelevant_of(
  const LabelledTransitions & x ) {
  std::vector< std::uint32_t > v;
  for( std::size_t l = 0 ; l < x.irrelevant.size() ; ++l )
   if( x.irrelevant[ l ] && ( x.n > 0 ) )
    v.push_back( std::uint32_t( l ) );
  return( v );
  }

 std::uint32_t f_n;                             ///< the states
 std::vector< std::uint32_t > v_goals;          ///< the goals
 std::vector< char > v_irrelevant;              ///< by label
 std::vector< std::uint64_t > v_start;          ///< rows of v_pred
 std::vector< std::pair< std::uint32_t , std::uint32_t > > v_pred;
                                       ///< ( source , label ) by target
 map_type f_map;                                ///< the map

 };  // end( class( ExplicitAbstraction ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- THE PROJECTIONS ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the options of a projection [see projection()]

struct ProjectionOptions {
 /// drop the abstract states that break a mutex [see MutexFactoredDomain]
 bool mutexes = false;
 /// drop the abstract states that the image of the initial state does not
 /// reach
 bool reachable_only = false;
 /// the most abstract states, beyond which projection() throws
 std::uint64_t max_states = std::uint64_t( 1 ) << 26;
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the map of the projection of the FactoredDomain D on a pattern
/** The abstract state of s is \f$ \sum_j s[ v_j ] \prod_{i < j} | D_{v_i} |
 * \f$, \f$ v_0 , v_1 , \ldots \f$ being the variables of the pattern in
 * their order: the numbering of projection(), which uses this map. It
 * refers to d, which must outlive it, and needs nothing of the
 * transitions, which may then be freed while the tables are kept. */

template< FactoredDomain D >
class ProjectionMap {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// the map of the projection of d on pattern
 /** Throws std::invalid_argument if a variable of pattern is out of range
  * or twice, or if the abstract states would be more than max_states (and
  * than \f$ 2^{32} - 1 \f$). */

 ProjectionMap( const D & d , std::vector< std::uint32_t > pattern ,
                std::uint64_t max_states = std::uint64_t( 1 ) << 26 )
  : p_d( &d ) , v_pattern( std::move( pattern ) ) ,
    v_mult( v_pattern.size() ) , v_range( v_pattern.size() ) {
  const std::size_t nv = d.num_variables();
  std::vector< char > seen( nv , 0 );
  for( std::size_t j = 0 ; j < v_pattern.size() ; ++j ) {
   const std::uint32_t v = v_pattern[ j ];
   if( ( v >= nv ) || seen[ v ] )
    throw( std::invalid_argument( "projection: bad pattern" ) );
   seen[ v ] = 1;
   v_range[ j ] = std::uint32_t( d.range( v ) );
   v_mult[ j ] = f_size;
   if( ( v_range[ j ] == 0 ) ||
       ( f_size > std::min< std::uint64_t >( max_states , 0xFFFFFFFFu ) /
                  v_range[ j ] ) )
    throw( std::invalid_argument( "projection: too many states" ) );
   f_size *= v_range[ j ];
   }
  }

/*-------------------------------- THE MAP ---------------------------------*/
 /// the number of the abstract states

 [[nodiscard]] std::uint64_t size( void ) const noexcept { return( f_size ); }

 /// the variables of the pattern

 [[nodiscard]] const std::vector< std::uint32_t > & pattern( void ) const
  noexcept { return( v_pattern ); }

 /// \f$ \prod_{i < j} | D_{v_i} | \f$, by position j in the pattern

 [[nodiscard]] const std::vector< std::uint64_t > & multipliers( void ) const
  noexcept { return( v_mult ); }

 /// \f$ | D_{v_j} | \f$, by position j in the pattern

 [[nodiscard]] const std::vector< std::uint32_t > & ranges( void ) const
  noexcept { return( v_range ); }

 /// the abstract state of s

 [[nodiscard]] std::uint64_t operator()( const typename D::state_type & s )
  const {
  std::uint64_t a = 0;
  for( std::size_t j = 0 ; j < v_pattern.size() ; ++j )
   a += std::uint64_t( p_d->value( s , v_pattern[ j ] ) ) * v_mult[ j ];
  return( a );
  }

 /// the abstract state of the state whose values are x [see
 /// factored_values()]

 [[nodiscard]] std::uint64_t of_values( std::span< const std::uint32_t > x )
  const noexcept {
  std::uint64_t a = 0;
  for( std::size_t j = 0 ; j < v_pattern.size() ; ++j )
   a += std::uint64_t( x[ v_pattern[ j ] ] ) * v_mult[ j ];
  return( a );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 const D * p_d;                                 ///< the Domain
 std::vector< std::uint32_t > v_pattern;        ///< the variables
 std::vector< std::uint64_t > v_mult;           ///< the multipliers
 std::vector< std::uint32_t > v_range;          ///< the ranges
 std::uint64_t f_size = 1;                      ///< the abstract states

 };  // end( class( ProjectionMap ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the maps of the projections of the FactoredDomain D on many patterns,
/// computed together
/** operator()( s , r ) reads the values of s once [see factored_values()]
 * and writes the abstract state of each pattern into r: the batch map of
 * a CostPartitionStore over projections. It refers to d, which must
 * outlive it. */

template< FactoredDomain D >
class ProjectionMaps {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 /// the maps of the projections of d on patterns [see ProjectionMap]

 ProjectionMaps( const D & d ,
                 const std::vector< std::vector< std::uint32_t > > & patterns ,
                 std::uint64_t max_states = std::uint64_t( 1 ) << 26 )
  : p_d( &d ) {
  for( const auto & p : patterns )
   v_maps.emplace_back( d , p , max_states );
  }

 /// the maps one by one

 [[nodiscard]] const std::vector< ProjectionMap< D > > & maps( void ) const
  noexcept { return( v_maps ); }

 /// the numbers of the abstract states, one per pattern

 [[nodiscard]] std::vector< std::uint64_t > sizes( void ) const {
  std::vector< std::uint64_t > n;
  for( const auto & m : v_maps )
   n.push_back( m.size() );
  return( n );
  }

 /// writes into r[ i ] the abstract state of s in the pattern i

 void operator()( const typename D::state_type & s ,
                  std::span< std::uint64_t > r ) const {
  thread_local std::vector< std::uint32_t > x;
  x.resize( p_d->num_variables() );
  factored_values( *p_d , s , std::span< std::uint32_t >( x ) );
  for( std::size_t i = 0 ; i < v_maps.size() ; ++i )
   r[ i ] = v_maps[ i ].of_values( std::span< const std::uint32_t >( x ) );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 const D * p_d;                                 ///< the Domain
 std::vector< ProjectionMap< D > > v_maps;      ///< by pattern

 };  // end( class( ProjectionMaps ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the projection of the FactoredDomain d on the variables pattern
/** The abstract state of s is that of ProjectionMap( d , pattern ), whose
 * map the abstraction keeps; the labels are the operators of d. An
 * operator with no effect on the pattern is irrelevant; one with an
 * effect has a transition from each abstract state that satisfies its
 * precondition restricted to the pattern, to the state that its effects
 * restricted to the pattern give, a self-loop if they change nothing; an
 * effect on v with no precondition on v gives a transition from every
 * value of v. The goals are the abstract states that satisfy the goal
 * restricted to the pattern.
 *
 * If d is a ConditionalFactoredDomain, a conditional effect on a variable
 * of the pattern is, at an abstract state a, false if a fact of its
 * condition on the pattern disagrees with a or one outside the pattern
 * disagrees with pre( o ), sure if every fact of its condition is on the
 * pattern and agrees with a or is outside and in pre( o ), and open
 * otherwise; the effects without a condition are sure. The values that a
 * variable v of the pattern may take after o are then those of the
 * effects on v taken in their order [see ConditionalFactoredDomain]: from
 * \f$ \{ a[ v ] \} \f$, a sure effect leaves its value alone, an open
 * one adds it, and a false one changes nothing. The operator has a
 * transition from a to each abstract state of the product of these sets,
 * so that each move of d from s to t of label o is a transition
 * \f$ \alpha( s ) \xrightarrow{o} \alpha( t ) \f$ of the projection:
 * an operator may have several transitions from one abstract state, the
 * goal distances, the saturated costs (the maximum over all the
 * transitions of a label) and the cost partitionings of this file need
 * nothing else, and the product, which ignores that the conditions of two
 * open effects may exclude each other, may only lower the distances.
 *
 * With options.mutexes, and if d is a MutexFactoredDomain, the abstract
 * states that satisfy both facts of a mutex lose their transitions and are
 * not goals; with options.reachable_only, so are those that the image of
 * the initial state does not reach. Both keep the numbering of the states,
 * and give an infinite distance to a state of d that maps to a state
 * dropped: they must stay off when the heuristic is evaluated on states
 * that need not be reachable [see FactoredDomain.h].
 *
 * The map refers to d, which must outlive the abstraction. Throws
 * std::invalid_argument if a variable of pattern is out of range or
 * twice, or if the abstract states would be more than
 * options.max_states. */

template< FactoredDomain D >
[[nodiscard]] ExplicitAbstraction< typename D::state_type > projection(
 const D & d , const std::vector< std::uint32_t > & pattern ,
 const ProjectionOptions & options = {} )
{
 using State = typename D::state_type;
 const ProjectionMap< D > map( d , pattern , options.max_states );
 const std::size_t nv = d.num_variables() , k = pattern.size();
 const std::vector< std::uint64_t > & mult = map.multipliers();
 const std::vector< std::uint32_t > & range = map.ranges();
 const std::uint64_t n = map.size();
 std::vector< int > where( nv , -1 );
 for( std::size_t j = 0 ; j < k ; ++j )
  where[ pattern[ j ] ] = int( j );
 auto digit = [ & ]( std::uint64_t a , std::size_t j ) {
  return( std::uint32_t( ( a / mult[ j ] ) % range[ j ] ) );
  };
 // the states kept
 std::vector< char > keep( n , 1 );
 if constexpr( MutexFactoredDomain< D > )
  if( options.mutexes )
   d.for_each_mutex( [ & ]( FactoredFact p , FactoredFact q ) {
    if( ( p.var >= nv ) || ( q.var >= nv ) || ( where[ p.var ] < 0 ) ||
        ( where[ q.var ] < 0 ) )
     return;
    const std::size_t jp = std::size_t( where[ p.var ] ) ,
                      jq = std::size_t( where[ q.var ] );
    for( std::uint64_t a = 0 ; a < n ; ++a )
     if( ( digit( a , jp ) == p.value ) && ( digit( a , jq ) == q.value ) )
      keep[ a ] = 0;
    } );
 // the transitions of each operator with an effect on the pattern: the
 // effects on it in their order, the unconditional ones first, each with
 // its condition facts on the pattern (cond[ c0 , c1 ), by position) and
 // open if a fact outside the pattern and outside pre( o ) conditions it;
 // the values that the position j may take after o are then out[ j ]
 struct Effect {
  std::uint32_t j , value , c0 , c1;
  bool open;
  };
 std::vector< typename ExplicitAbstraction< State >::Transition > tr;
 std::vector< std::uint32_t > irrelevant;
 const std::size_t no = d.num_operators();
 const bool conditional = has_conditional_effects( d );
 std::vector< std::int64_t > pre( k ) , known;
 std::vector< Effect > eff;
 std::vector< FactoredFact > cond;
 std::vector< std::uint32_t > touched , out , start( k + 1 ) , pick( k );
 if( conditional )
  known.assign( nv , -1 );
 for( std::uint32_t o = 0 ; o < no ; ++o ) {
  std::fill( pre.begin() , pre.end() , -1 );
  eff.clear();
  cond.clear();
  for_each_pre( d , o , [ & ]( std::uint32_t v , std::uint32_t x ) {
   if( v >= nv )
    return;
   if( where[ v ] >= 0 )
    pre[ std::size_t( where[ v ] ) ] = x;
   if( conditional )
    known[ v ] = x;
   } );
  for_each_eff( d , o , [ & ]( std::uint32_t v , std::uint32_t x ) {
   if( ( v < nv ) && ( where[ v ] >= 0 ) )
    eff.push_back( { std::uint32_t( where[ v ] ) , x , 0 , 0 , false } );
   } );
  if constexpr( ConditionalFactoredDomain< D > )
   if( conditional ) {
    d.for_each_conditional_effect( o , [ & ]( std::uint32_t v ,
                                              std::uint32_t x ,
                                              std::span< const FactoredFact >
                                               c ) {
     if( ( v >= nv ) || ( where[ v ] < 0 ) )
      return;
     Effect e{ std::uint32_t( where[ v ] ) , x ,
               std::uint32_t( cond.size() ) , 0 , false };
     for( const FactoredFact & f : c )
      if( ( f.var < nv ) && ( where[ f.var ] >= 0 ) )
       cond.push_back( { std::uint32_t( where[ f.var ] ) , f.value } );
      else
       if( ( f.var < nv ) && ( known[ f.var ] >= 0 ) ) {
        if( std::uint32_t( known[ f.var ] ) != f.value ) {
         cond.resize( e.c0 );                 // pre( o ) excludes it
         return;
         }
        }
       else
        e.open = true;
     e.c1 = std::uint32_t( cond.size() );
     eff.push_back( e );
     } );
    for_each_pre( d , o , [ & ]( std::uint32_t v , std::uint32_t ) {
     if( v < nv )
      known[ v ] = -1;
     } );
    }
  if( eff.empty() ) {
   irrelevant.push_back( o );
   continue;
   }
  std::stable_sort( eff.begin() , eff.end() ,
                    []( const Effect & e , const Effect & f ) {
                     return( e.j < f.j );
                     } );
  touched.clear();
  for( const Effect & e : eff )
   if( touched.empty() || ( touched.back() != e.j ) )
    touched.push_back( e.j );
  for( std::uint64_t a = 0 ; a < n ; ++a ) {
   if( ! keep[ a ] )
    continue;
   bool ok = true;
   for( std::size_t j = 0 ; ok && ( j < k ) ; ++j )
    ok = ( pre[ j ] < 0 ) || ( std::uint32_t( pre[ j ] ) == digit( a , j ) );
   if( ! ok )
    continue;
   // out[ start[ i ] , start[ i + 1 ] ): the values of touched[ i ], by
   // the effects in their order: a sure one leaves its value alone, an
   // open one adds it, a false one changes nothing
   out.clear();
   std::uint64_t base = a;
   std::size_t e = 0;
   for( std::size_t i = 0 ; i < touched.size() ; ++i ) {
    const std::uint32_t j = touched[ i ] , x = digit( a , j );
    base -= x * mult[ j ];
    start[ i ] = std::uint32_t( out.size() );
    out.push_back( x );
    for( ; ( e < eff.size() ) && ( eff[ e ].j == j ) ; ++e ) {
     bool holds = true;
     for( std::uint32_t c = eff[ e ].c0 ; holds && ( c < eff[ e ].c1 ) ; ++c )
      holds = digit( a , cond[ c ].var ) == cond[ c ].value;
     if( ! holds )
      continue;
     if( ! eff[ e ].open )
      out.resize( start[ i ] );
     if( std::find( out.begin() + start[ i ] , out.end() ,
                    eff[ e ].value ) == out.end() )
      out.push_back( eff[ e ].value );
     }
    }
   start[ touched.size() ] = std::uint32_t( out.size() );
   // a transition to each state of the product of the out[ j ]
   std::fill( pick.begin() , pick.end() , 0 );
   for( ; ; ) {
    std::uint64_t b = base;
    for( std::size_t i = 0 ; i < touched.size() ; ++i )
     b += std::uint64_t( out[ start[ i ] + pick[ i ] ] ) *
          mult[ touched[ i ] ];
    if( keep[ b ] )
     tr.push_back( { std::uint32_t( a ) , o , std::uint32_t( b ) } );
    std::size_t i = 0;
    for( ; i < touched.size() ; ++i )
     if( ++pick[ i ] < start[ i + 1 ] - start[ i ] )
      break;
     else
      pick[ i ] = 0;
    if( i == touched.size() )
     break;
    }
   }
  }
 // the goals
 std::vector< std::int64_t > goal( k , -1 );
 d.for_each_goal_fact( [ & ]( std::uint32_t v , std::uint32_t x ) {
  if( ( v < nv ) && ( where[ v ] >= 0 ) )
   goal[ std::size_t( where[ v ] ) ] = x;
  } );
 if( options.reachable_only ) {
  std::vector< std::vector< std::uint32_t > > succ( n );
  for( const auto & t : tr )
   succ[ t.a ].push_back( t.b );
  std::vector< char > seen( n , 0 );
  const std::uint64_t a0 = map( d.initial_state() );
  std::vector< std::uint64_t > stack;
  if( keep[ a0 ] ) {
   seen[ a0 ] = 1;
   stack.push_back( a0 );
   }
  while( ! stack.empty() ) {
   const std::uint64_t a = stack.back();
   stack.pop_back();
   for( std::uint32_t b : succ[ a ] )
    if( ! seen[ b ] ) {
     seen[ b ] = 1;
     stack.push_back( b );
     }
   }
  for( std::uint64_t a = 0 ; a < n ; ++a )
   keep[ a ] = keep[ a ] && seen[ a ];
  std::erase_if( tr , [ & ]( const auto & t ) {
   return( ! keep[ t.a ] || ! keep[ t.b ] );
   } );
  }
 std::vector< std::uint32_t > goals;
 for( std::uint64_t a = 0 ; a < n ; ++a ) {
  bool ok = keep[ a ] != 0;
  for( std::size_t j = 0 ; ok && ( j < k ) ; ++j )
   ok = ( goal[ j ] < 0 ) || ( std::uint32_t( goal[ j ] ) == digit( a , j ) );
  if( ok )
   goals.push_back( std::uint32_t( a ) );
  }
 return( ExplicitAbstraction< State >( std::uint32_t( n ) ,
                                       std::move( goals ) , tr ,
                                       std::uint32_t( no ) , irrelevant ,
                                       map ) );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- THE PATTERNS -------------------------------*/
/*--------------------------------------------------------------------------*/
/// the arcs of the causal graph of a FactoredDomain [see causal_graph()]

struct CausalGraph {
 /// pre[ v ]: the variables u with a precondition arc u -> v, i.e., in
 /// \f$ pre( o ) \f$ of an operator o with an effect on v, or in the
 /// condition of a conditional effect on v, u \f$ \neq \f$ v
 std::vector< std::vector< std::uint32_t > > pre;
 /// eff[ v ]: the variables w with an effect arc to v, i.e., with an
 /// effect, possibly conditional, of an operator o with an effect on v,
 /// w \f$ \neq \f$ v
 std::vector< std::vector< std::uint32_t > > eff;
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the options of interesting_patterns()

struct PatternOptions {
 /// the most variables of a pattern
 std::size_t max_size = 2;
 /// the most abstract states of a pattern
 std::uint64_t max_states = std::uint64_t( 1 ) << 20;
 /// the most abstract states of all the patterns
 std::uint64_t max_total = std::uint64_t( 1 ) << 24;
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the causal graph of the operators of d, its lists sorted, without
/// repetitions [see CausalGraph]

template< FactoredDomain D >
[[nodiscard]] CausalGraph causal_graph( const D & d )
{
 const std::size_t nv = d.num_variables();
 CausalGraph g{ std::vector< std::vector< std::uint32_t > >( nv ) ,
                std::vector< std::vector< std::uint32_t > >( nv ) };
 std::vector< std::uint32_t > pre , eff;
 for( std::uint32_t o = 0 ; o < d.num_operators() ; ++o ) {
  pre.clear();
  eff.clear();
  for_each_pre( d , o , [ & ]( std::uint32_t v , std::uint32_t ) {
   pre.push_back( v );
   } );
  for_each_eff( d , o , [ & ]( std::uint32_t v , std::uint32_t ) {
   eff.push_back( v );
   } );
  if constexpr( ConditionalFactoredDomain< D > )
   if( d.has_conditional_effects() )
    d.for_each_conditional_effect( o , [ & ]( std::uint32_t v ,
                                              std::uint32_t ,
                                              std::span< const FactoredFact >
                                               c ) {
     eff.push_back( v );
     for( const FactoredFact & f : c )
      if( f.var != v )
       g.pre[ v ].push_back( f.var );
     } );
  for( std::uint32_t v : eff ) {
   for( std::uint32_t u : pre )
    if( u != v )
     g.pre[ v ].push_back( u );
   for( std::uint32_t w : eff )
    if( w != v )
     g.eff[ v ].push_back( w );
   }
  }
 for( auto * a : { &g.pre , &g.eff } )
  for( auto & l : *a ) {
   std::sort( l.begin() , l.end() );
   l.erase( std::unique( l.begin() , l.end() ) , l.end() );
   }
 return( g );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the interesting patterns of d (Pommerening, Röger and Helmert, IJCAI
/// 2013), given its causal graph cg and its goal variables goals
/** The patterns of one variable are the goal variables, by increasing
 * index; those of k + 1 variables extend each pattern of k, in the order
 * of the level before, by each variable that an arc of cg, in either
 * direction, links to one of its variables, by increasing index. A
 * pattern, its variables sorted, is kept the first time it is generated,
 * if it has at most options.max_states abstract states (the product of
 * the ranges), if the total of the patterns kept stays within
 * options.max_total, if the graph of the arcs of cg among its variables is
 * weakly connected, and if each of its variables reaches a goal variable
 * of the pattern by precondition arcs within it; the result lists the
 * patterns by size, up to options.max_size variables, in the order in
 * which they are kept. Throws std::invalid_argument if cg has not one list
 * per variable, or if a variable is out of range. */

template< FactoredDomain D >
[[nodiscard]] std::vector< std::vector< std::uint32_t > >
interesting_patterns( const D & d , const CausalGraph & cg ,
                      std::span< const std::uint32_t > goals ,
                      const PatternOptions & options = {} )
{
 const std::size_t nv = d.num_variables();
 if( ( cg.pre.size() != nv ) || ( cg.eff.size() != nv ) )
  throw( std::invalid_argument( "interesting_patterns: one list per "
                                "variable" ) );
 // the precondition arcs into each variable, and the variables linked
 // to each by an arc of any kind
 std::vector< std::vector< std::uint32_t > > pred( nv ) , adj( nv );
 for( std::uint32_t v = 0 ; v < nv ; ++v ) {
  for( std::uint32_t u : cg.pre[ v ] ) {
   if( u >= nv )
    throw( std::invalid_argument( "interesting_patterns: bad arc" ) );
   if( u != v ) {
    pred[ v ].push_back( u );
    adj[ v ].push_back( u );
    adj[ u ].push_back( v );
    }
   }
  for( std::uint32_t w : cg.eff[ v ] ) {
   if( w >= nv )
    throw( std::invalid_argument( "interesting_patterns: bad arc" ) );
   if( w != v ) {
    adj[ v ].push_back( w );
    adj[ w ].push_back( v );
    }
   }
  }
 for( auto * g : { &pred , &adj } )
  for( auto & l : *g ) {
   std::sort( l.begin() , l.end() );
   l.erase( std::unique( l.begin() , l.end() ) , l.end() );
   }
 std::vector< char > goal( nv , 0 );
 for( std::uint32_t v : goals ) {
  if( v >= nv )
   throw( std::invalid_argument( "interesting_patterns: bad goal" ) );
  goal[ v ] = 1;
  }

 using Pattern = std::vector< std::uint32_t >;
 const auto in = []( const Pattern & p , std::uint32_t v ) {
  return( std::binary_search( p.begin() , p.end() , v ) );
  };
 // weakly connected, and every variable reaches a goal variable
 const auto interesting = [ & ]( const Pattern & p ) {
  std::vector< std::uint32_t > seen{ p[ 0 ] };
  for( std::size_t i = 0 ; i < seen.size() ; ++i )
   for( std::uint32_t u : adj[ seen[ i ] ] )
    if( in( p , u ) &&
        ( std::find( seen.begin() , seen.end() , u ) == seen.end() ) )
     seen.push_back( u );
  if( seen.size() < p.size() )
   return( false );
  seen.clear();
  for( std::uint32_t v : p )
   if( goal[ v ] )
    seen.push_back( v );
  for( std::size_t i = 0 ; i < seen.size() ; ++i )
   for( std::uint32_t u : pred[ seen[ i ] ] )
    if( in( p , u ) &&
        ( std::find( seen.begin() , seen.end() , u ) == seen.end() ) )
     seen.push_back( u );
  return( seen.size() == p.size() );
  };
 // the abstract states, up to the first product beyond the cap
 const auto states = [ & ]( const Pattern & p ) {
  std::uint64_t n = 1;
  for( std::uint32_t v : p ) {
   n *= std::uint64_t( d.range( v ) );
   if( n > options.max_states )
    break;
   }
  return( n );
  };

 std::vector< Pattern > all , level;
 std::set< Pattern > known;
 std::uint64_t total = 0;
 const auto add = [ & ]( Pattern && p , std::vector< Pattern > & to ) {
  const std::uint64_t n = states( p );
  if( ( n > options.max_states ) || ( total + n > options.max_total ) ||
      ( ! known.insert( p ).second ) || ( ! interesting( p ) ) )
   return;
  total += n;
  to.push_back( std::move( p ) );
  };
 for( std::uint32_t v = 0 ; v < nv ; ++v )
  if( goal[ v ] )
   add( { v } , level );
 for( std::size_t size = 1 ; ( size <= options.max_size ) &&
                             ! level.empty() ; ++size ) {
  all.insert( all.end() , level.begin() , level.end() );
  if( size == options.max_size )
   break;
  std::vector< Pattern > next;
  for( const Pattern & p : level )
   for( std::uint32_t u : p )
    for( std::uint32_t v : adj[ u ] )
     if( ! in( p , v ) ) {
      Pattern q = p;
      q.insert( std::upper_bound( q.begin() , q.end() , v ) , v );
      add( std::move( q ) , next );
      }
  level = std::move( next );
  }
 return( all );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the interesting patterns of d, with its causal graph and its goal
/// variables [see the function above]

template< FactoredDomain D >
[[nodiscard]] std::vector< std::vector< std::uint32_t > >
interesting_patterns( const D & d , const PatternOptions & options = {} )
{
 std::vector< std::uint32_t > goals;
 d.for_each_goal_fact( [ & ]( std::uint32_t v , std::uint32_t ) {
  goals.push_back( v );
  } );
 return( interesting_patterns( d , causal_graph( d ) ,
                               std::span< const std::uint32_t >( goals ) ,
                               options ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the goal distances of the states of s under cost, one per label
/** cost[ l ] is an integer, cp_infinity (the label is not usable) or
 * -cp_infinity; the distances are integers, cp_infinity for the states
 * that reach no goal and -cp_infinity for those that reach a cycle of
 * negative cost on a path to a goal. With all the costs \f$ \geq 0 \f$ it
 * is a search of Dijkstra backward from the goals; otherwise the search
 * corrects the labels in the order of a queue, and a state put in the
 * queue more than N times, i.e., lowered in more than N passes over the
 * queue, lies on a path to a negative cycle and gets \f$ -\infty \f$, as
 * all the states that reach it (a state may be lowered several times in a
 * pass, once per successor, with no negative cycle). Throws
 * std::invalid_argument if cost has not num_labels() entries. */

template< LabelledSpace S >
[[nodiscard]] std::vector< std::int64_t > goal_distances(
 const S & s , std::span< const std::int64_t > cost )
{
 if( cost.size() != s.num_labels() )
  throw( std::invalid_argument( "goal_distances: one cost per label" ) );
 const std::uint64_t n = s.size();
 std::vector< std::int64_t > d( n , cp_infinity );
 const bool general = std::any_of( cost.begin() , cost.end() ,
                                   []( std::int64_t c ) { return( c < 0 ); } );
 auto usable = [ & ]( std::uint64_t a , std::uint64_t b , std::uint32_t l ) {
  return( ( a != b ) && ! s.is_irrelevant( l ) &&
          ( cost[ l ] < cp_infinity ) );
  };
 if( ! general ) {
  using Item = std::pair< std::int64_t , std::uint64_t >;
  std::priority_queue< Item , std::vector< Item > , std::greater< Item > > q;
  s.for_each_goal( [ & ]( std::uint64_t g ) {
   d[ g ] = 0;
   q.emplace( 0 , g );
   } );
  while( ! q.empty() ) {
   const std::int64_t c = q.top().first;
   const std::uint64_t b = q.top().second;
   q.pop();
   if( c > d[ b ] )
    continue;
   s.for_each_labelled_predecessor( b , [ & ]( std::uint64_t a ,
                                               std::uint32_t l ) {
    if( usable( a , b , l ) && ( c + cost[ l ] < d[ a ] ) ) {
     d[ a ] = c + cost[ l ];
     q.emplace( d[ a ] , a );
     }
    } );
   }
  return( d );
  }
 // label correcting, then -infinity spread backward
 std::vector< std::uint64_t > passes( n , 0 );
 std::vector< char > queued( n , 0 );
 std::deque< std::uint64_t > q , minus;
 s.for_each_goal( [ & ]( std::uint64_t g ) {
  d[ g ] = 0;
  q.push_back( g );
  queued[ g ] = 1;
  passes[ g ] = 1;
  } );
 while( ! q.empty() ) {
  const std::uint64_t b = q.front();
  q.pop_front();
  queued[ b ] = 0;
  if( d[ b ] == -cp_infinity )
   continue;
  s.for_each_labelled_predecessor( b , [ & ]( std::uint64_t a ,
                                              std::uint32_t l ) {
   if( ! usable( a , b , l ) || ( d[ a ] == -cp_infinity ) )
    return;
   const std::int64_t v = cost[ l ] <= -cp_infinity ? -cp_infinity
                                                    : d[ b ] + cost[ l ];
   if( v >= d[ a ] )
    return;
   if( ( v == -cp_infinity ) || ( ! queued[ a ] && ( ++passes[ a ] > n ) ) ) {
    d[ a ] = -cp_infinity;
    minus.push_back( a );
    return;
    }
   d[ a ] = v;
   if( ! queued[ a ] ) {
    queued[ a ] = 1;
    q.push_back( a );
    }
   } );
  }
 while( ! minus.empty() ) {
  const std::uint64_t b = minus.front();
  minus.pop_front();
  s.for_each_labelled_predecessor( b , [ & ]( std::uint64_t a ,
                                              std::uint32_t l ) {
   if( usable( a , b , l ) && ( d[ a ] != -cp_infinity ) ) {
    d[ a ] = -cp_infinity;
    minus.push_back( a );
    }
   } );
  }
 return( d );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the saturated cost function of s and of its goal distances h
/** One cost per label [see the file header]: 0 for the irrelevant labels,
 * -cp_infinity for a label of no transition between two states of finite
 * distance. Throws std::invalid_argument if h has not size() entries. */

template< LabelledSpace S >
[[nodiscard]] std::vector< std::int64_t > saturated_costs(
 const S & s , std::span< const std::int64_t > h )
{
 if( h.size() != s.size() )
  throw( std::invalid_argument( "saturated_costs: one distance per "
                                "state" ) );
 auto finite = []( std::int64_t x ) {
  return( ( x < cp_infinity ) && ( x > -cp_infinity ) );
  };
 std::vector< std::int64_t > scf( s.num_labels() , -cp_infinity );
 for( std::uint32_t l = 0 ; l < scf.size() ; ++l )
  if( s.is_irrelevant( l ) )
   scf[ l ] = 0;
 for( std::uint64_t b = 0 ; b < s.size() ; ++b )
  if( finite( h[ b ] ) )
   s.for_each_labelled_predecessor( b , [ & ]( std::uint64_t a ,
                                               std::uint32_t l ) {
    if( finite( h[ a ] ) && ! s.is_irrelevant( l ) )
     scf[ l ] = std::max( scf[ l ] , h[ a ] - h[ b ] );
    } );
 return( scf );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the table of an order from the goal distances h
/** cp_dead_end for \f$ +\infty \f$, cp_minus_infinity for \f$ -\infty \f$.
 * Throws std::overflow_error if a finite distance does not fit 32 bits. */

[[nodiscard]] inline std::vector< std::int32_t > cp_table(
 std::span< const std::int64_t > h )
{
 std::vector< std::int32_t > t( h.size() );
 for( std::size_t i = 0 ; i < h.size() ; ++i )
  if( h[ i ] >= cp_infinity )
   t[ i ] = cp_dead_end;
  else
   if( h[ i ] <= -cp_infinity )
    t[ i ] = cp_minus_infinity;
   else {
    if( ( h[ i ] >= cp_dead_end ) || ( h[ i ] <= cp_minus_infinity ) )
     throw( std::overflow_error( "cp_table: a distance exceeds 32 bits" ) );
    t[ i ] = std::int32_t( h[ i ] );
    }
 return( t );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

namespace detail {

 /// throws std::invalid_argument, naming who, if a cost is negative: the
 /// saturated cost partitioning is admissible under costs \f$ \geq 0 \f$
 /// (Theorem 5.28 of the manual), which keep every cost left \f$ \geq 0
 /// \f$
 inline void cp_check_costs( std::span< const std::int64_t > cost ,
                             const char * who ) {
  if( std::any_of( cost.begin() , cost.end() ,
                   []( std::int64_t c ) { return( c < 0 ); } ) )
   throw( std::invalid_argument( std::string( who ) + ": a negative "
                                 "cost" ) );
  }

 }  // end( namespace detail )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the tables of the saturated cost partitioning of the spaces s in the
/// order given, under the costs cost
/** One table per space [see the file header], empty for those not in
 * order, which then count 0. Throws std::invalid_argument if a cost is
 * negative, if order has an index out of range or twice, or if cost has
 * not the labels of a space. */

template< LabelledSpace S >
[[nodiscard]] std::vector< std::vector< std::int32_t > > saturated_partition(
 std::span< const S > s , std::span< const std::uint32_t > order ,
 std::span< const std::int64_t > cost )
{
 detail::cp_check_costs( cost , "saturated_partition" );
 std::vector< std::vector< std::int32_t > > tables( s.size() );
 std::vector< char > seen( s.size() , 0 );
 std::vector< std::int64_t > r( cost.begin() , cost.end() );
 for( std::uint32_t i : order ) {
  if( ( i >= s.size() ) || seen[ i ] )
   throw( std::invalid_argument( "saturated_partition: bad order" ) );
  seen[ i ] = 1;
  const auto h = goal_distances( s[ i ] , std::span< const std::int64_t >(
                                                                     r ) );
  const auto scf = saturated_costs( s[ i ] ,
                                    std::span< const std::int64_t >( h ) );
  for( std::size_t l = 0 ; l < r.size() ; ++l )
   if( r[ l ] < cp_infinity ) {
    if( scf[ l ] <= -cp_infinity )
     r[ l ] = cp_infinity;
    else
     r[ l ] -= scf[ l ];
    }
  tables[ i ] = cp_table( h );
  }
 return( tables );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a random order of n spaces, drawn by the seed

[[nodiscard]] inline std::vector< std::uint32_t > random_order(
 std::size_t n , std::uint64_t seed )
{
 std::vector< std::uint32_t > o( n );
 std::iota( o.begin() , o.end() , 0u );
 std::mt19937_64 gen( seed );
 std::shuffle( o.begin() , o.end() , gen );
 return( o );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the greedy order of the spaces of distances h and saturated costs scf
/// under a cost function, for the abstract states at
/** Each space \f$ \alpha \f$ gets the score
 * \f$ h_\alpha( a_\alpha ) / \max( 1 , \sum_l \mathrm{stolen}_\alpha( l ) )
 * \f$, where \f$ h_\alpha \f$ and \f$ \mathrm{scf}_\alpha \f$ are its
 * distances and its saturated costs under the whole cost function,
 * \f$ a_\alpha \f$ = at[ \f$ \alpha \f$ ] and
 *
 * \f[
 *   \mathrm{stolen}_\alpha( l ) = \max\Bigl( 0 , \min\bigl(
 *     \mathrm{scf}_\alpha( l ) , \textstyle\sum_{\beta \neq \alpha}
 *     \max( 0 , \mathrm{scf}_\beta( l ) ) \bigr) \Bigr) ,
 * \f]
 *
 * the costs that \f$ \alpha \f$ takes from the others (the score h/stolen
 * of Seipp, Keller and Helmert, JAIR 2020); the order is that of the
 * decreasing scores, the index breaking the ties. A space whose state is
 * a dead end comes first. Throws std::invalid_argument if h, scf and at
 * differ in length. */

[[nodiscard]] inline std::vector< std::uint32_t > greedy_order(
 std::span< const std::vector< std::int64_t > > h ,
 std::span< const std::vector< std::int64_t > > scf ,
 std::span< const std::uint64_t > at )
{
 if( ( at.size() != h.size() ) || ( scf.size() != h.size() ) )
  throw( std::invalid_argument( "greedy_order: one state per space" ) );
 const std::size_t m = h.size();
 const std::size_t labels = m > 0 ? scf[ 0 ].size() : 0;
 std::vector< double > hv( m ) , positive( labels , 0 );
 for( std::size_t i = 0 ; i < m ; ++i ) {
  const std::int64_t v = h[ i ][ at[ i ] ];
  hv[ i ] = v >= cp_infinity ? std::numeric_limits< double >::infinity()
            : v <= -cp_infinity ? 0 : double( std::max< std::int64_t >( v ,
                                                                        0 ) );
  for( std::size_t l = 0 ; l < labels ; ++l )
   positive[ l ] += double( std::max< std::int64_t >( scf[ i ][ l ] , 0 ) );
  }
 std::vector< double > score( m );
 for( std::size_t i = 0 ; i < m ; ++i ) {
  double stolen = 0;
  for( std::size_t l = 0 ; l < labels ; ++l ) {
   const double mine = double( std::max< std::int64_t >( scf[ i ][ l ] ,
                                                         0 ) );
   stolen += std::max( 0.0 , std::min( mine , positive[ l ] - mine ) );
   }
  score[ i ] = hv[ i ] / std::max( 1.0 , stolen );
  }
 std::vector< std::uint32_t > o( m );
 std::iota( o.begin() , o.end() , 0u );
 std::stable_sort( o.begin() , o.end() , [ & ]( std::uint32_t a ,
                                                std::uint32_t b ) {
  return( score[ a ] > score[ b ] );
  } );
 return( o );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the greedy order of the spaces s for the abstract states at, under cost
/** The order above, with the distances and the saturated costs of each
 * space under cost computed here. */

template< LabelledSpace S >
[[nodiscard]] std::vector< std::uint32_t > greedy_order(
 std::span< const S > s , std::span< const std::uint64_t > at ,
 std::span< const std::int64_t > cost )
{
 std::vector< std::vector< std::int64_t > > h( s.size() ) , scf( s.size() );
 for( std::size_t i = 0 ; i < s.size() ; ++i ) {
  h[ i ] = goal_distances( s[ i ] , cost );
  scf[ i ] = saturated_costs( s[ i ] ,
                              std::span< const std::int64_t >( h[ i ] ) );
  }
 return( greedy_order( std::span< const std::vector< std::int64_t > >( h ) ,
                       std::span< const std::vector< std::int64_t > >( scf ) ,
                       at ) );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- THE RANDOM WALKS ---------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// a predicate that holds for no state
 struct cp_never_dead {
  template< class State >
  [[nodiscard]] bool operator()( const State & ) const noexcept {
   return( false );
   }
  };

 /// the number of successes in n trials of probability 1/2, from the bits
 /// of the 64-bit words of gen
 template< class Gen >
 [[nodiscard]] std::size_t cp_binomial_half( Gen & gen , std::size_t n )
 {
  std::size_t k = 0;
  for( ; n >= 64 ; n -= 64 )
   k += std::size_t( std::popcount( std::uint64_t( gen() ) ) );
  if( n > 0 )
   k += std::size_t( std::popcount( std::uint64_t( gen() ) >> ( 64 - n ) ) );
  return( k );
  }

 }  // end( namespace detail )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the mean length \f$ \hat d = \lceil h_0 / \bar c \rceil \f$ of the
/// random walks from a state of heuristic h0, \f$ \bar c \f$ being
/// mean_cost, the mean cost of the moves, or 1 if it is not > 0
/** 0 if h0 is not finite and > 0. */

[[nodiscard]] inline std::size_t walk_length( double h0 , double mean_cost )
{
 if( ! ( h0 > 0 ) || ! std::isfinite( h0 ) )
  return( 0 );
 return( std::size_t( std::ceil( h0 / ( mean_cost > 0 ? mean_cost : 1 ) ) ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the state at the end of a random walk from init
/** The length is drawn from the binomial distribution of 2 mean_length
 * trials of probability 1/2, of mean mean_length (Haslum et al., AAAI
 * 2007). Each step moves to a successor drawn uniformly among those that
 * successors( s , f ) lists by calls f( t , c ), c being the cost; a state
 * with no successor, or a successor t with dead( t ) true, sends the walk
 * back to init, from which it takes the steps left. The draws read the
 * 64-bit words of gen (e.g., std::mt19937_64), so that a seed gives the
 * same walks on every platform. */

template< class State , class Successors , class Gen ,
          class Dead = detail::cp_never_dead >
[[nodiscard]] State random_walk_state( const State & init ,
                                       Successors && successors ,
                                       std::size_t mean_length , Gen & gen ,
                                       Dead && dead = Dead() )
{
 const std::size_t len = detail::cp_binomial_half( gen , 2 * mean_length );
 State s = init;
 std::vector< State > next;
 for( std::size_t i = 0 ; i < len ; ++i ) {
  next.clear();
  successors( std::as_const( s ) , [ & ]( const State & t , auto && ) {
   next.push_back( t );
   } );
  if( next.empty() ) {
   s = init;
   continue;
   }
  State & t = next[ random_below( gen , next.size() ) ];
  if( dead( std::as_const( t ) ) )
   s = init;
  else
   s = std::move( t );
  }
 return( s );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the state at the end of a random walk from the initial state of the
/// Domain d, over its successors [see the function above]
/** The heuristic values that for_each_successor() computes are not read,
 * and the value of the parent passed to it is 0. */

template< Domain D , class Gen , class Dead = detail::cp_never_dead >
[[nodiscard]] state_t< D > random_walk_state( const D & d ,
                                              std::size_t mean_length ,
                                              Gen & gen ,
                                              Dead && dead = Dead() )
{
 using State = state_t< D >;
 using Cost = cost_t< D >;
 return( random_walk_state( d.initial_state() ,
                            [ & ]( const State & s , auto && f ) {
                             d.for_each_successor( s , Cost( 0 ) ,
                                                   [ & ]( const State & t ,
                                                          Cost c , Cost ) {
                              f( t , c );
                              } );
                             } , mean_length , gen ,
                            std::forward< Dead >( dead ) ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS CostPartitionStore -----------------------*/
/*--------------------------------------------------------------------------*/
/// the tables of the cost partitionings of several orders over the same
/// abstractions, and the maximum of their sums
/** The store holds m abstractions, each by its number of abstract states
 * and its map from the states of type State (or one batch map for all of
 * them, e.g., ProjectionMaps, which reads the values of a state once),
 * and the orders added by
 * add_order(): an order is a table of 32-bit entries per abstraction
 * (empty if the order does not use it), the entries being the goal
 * distances times its scale. The value of an order at s is
 * \f$ \sum_i t_i[ \alpha_i( s ) ] / \mathrm{scale} \f$, that of the store
 * the maximum over the orders, and the heuristic, with integral costs,
 * \f$ \lceil v - \epsilon \rceil \f$ (since the optimal cost is an
 * integer), with \f$ \epsilon \f$ the error of the floating-point division,
 * and at least 0. An entry cp_dead_end makes s a dead end; an entry
 * cp_minus_infinity makes its order count nothing at s.
 *
 * The orders are appended and never moved: add_order() may run while
 * searches read the store on other threads, which see each order once it
 * is complete; the heuristic of a state may then grow during a search,
 * and stays admissible. A table whose entries are all 0 is not stored,
 * since it adds nothing to a sum, and the tables equal to one already
 * stored for the same abstraction point to it, found by a hash of the
 * contents checked by comparison: bytes() counts each table once. */

template< class State >
class CostPartitionStore {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 /// the map of an abstraction
 using map_type = std::function< std::uint64_t( const State & ) >;

 /// the maps of all the abstractions at once: writes into r[ i ] the
 /// abstract state of s in the abstraction i [e.g., ProjectionMaps]
 using batch_type = std::function< void( const State & ,
                                         std::span< std::uint64_t > ) >;

/*------------------------------ CONSTRUCTORS ------------------------------*/
 /// the store of the abstractions with the numbers of states sizes and
 /// the maps maps; integral tells that the costs of the Domain are
 /// integers
 /** Throws std::invalid_argument if sizes and maps differ in length. */

 CostPartitionStore( std::vector< std::uint64_t > sizes ,
                     std::vector< map_type > maps , bool integral = true )
  : v_sizes( std::move( sizes ) ) , v_maps( std::move( maps ) ) ,
    f_integral( integral ) {
  if( v_sizes.size() != v_maps.size() )
   throw( std::invalid_argument( "CostPartitionStore: one map per size" ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the store of the abstractions with the numbers of states sizes, all
 /// mapped at once by batch (e.g., the projections of a FactoredDomain by
 /// ProjectionMaps, which reads the values of a state once)

 CostPartitionStore( std::vector< std::uint64_t > sizes , batch_type batch ,
                     bool integral = true )
  : v_sizes( std::move( sizes ) ) , f_batch( std::move( batch ) ) ,
    f_integral( integral ) {
  if( ! f_batch )
   throw( std::invalid_argument( "CostPartitionStore: no batch map" ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the store of the abstractions a, which must outlive it

 template< class A >
  requires Abstraction< A , State >
 explicit CostPartitionStore( std::span< const A > a ,
                              bool integral = true )
  : f_integral( integral ) {
  for( const A & x : a ) {
   v_sizes.push_back( x.size() );
   v_maps.emplace_back( [ p = &x ]( const State & s ) {
    return( std::uint64_t( p->abstract_state( s ) ) );
    } );
   }
  }

 CostPartitionStore( const CostPartitionStore & ) = delete;

 CostPartitionStore & operator=( const CostPartitionStore & ) = delete;

/*--------------------------- ADDING THE ORDERS ----------------------------*/
 /// appends the order of the tables, whose entries are the distances
 /// times scale; returns its index
 /** Throws std::invalid_argument if the tables are not one per
  * abstraction, each empty or of its size, or if scale is not > 0. */

 std::size_t add_order( std::vector< std::vector< std::int32_t > > tables ,
                        double scale = 1 ) {
  if( tables.size() != v_sizes.size() )
   throw( std::invalid_argument( "CostPartitionStore::add_order: one table "
                                 "per abstraction" ) );
  for( std::size_t i = 0 ; i < tables.size() ; ++i )
   if( ! tables[ i ].empty() && ( tables[ i ].size() != v_sizes[ i ] ) )
    throw( std::invalid_argument( "CostPartitionStore::add_order: a table "
                                  "of the wrong size" ) );
  if( ! ( scale > 0 ) )
   throw( std::invalid_argument( "CostPartitionStore::add_order: scale "
                                 "must be > 0" ) );
  auto o = std::make_unique< Order >();
  o->scale = scale;
  o->tables.assign( tables.size() , nullptr );
  const std::lock_guard< std::mutex > lock( f_mutex );
  if( ! v_pool )
   v_pool = std::make_unique< Pool[] >( v_sizes.size() );
  for( std::size_t i = 0 ; i < tables.size() ; ++i ) {
   const auto & t = tables[ i ];
   if( std::all_of( t.begin() , t.end() ,
                    []( std::int32_t x ) { return( x == 0 ); } ) )
    continue;                                  // nothing, or all 0
   o->tables[ i ] = share( i , t );
   o->used.push_back( std::uint32_t( i ) );
   if( std::any_of( t.begin() , t.end() ,
                    []( std::int32_t x ) { return( x < 0 ); } ) )
    o->nonnegative = false;
   }
  const std::size_t k = f_count.load( std::memory_order_relaxed );
  if( scale != 1 )
   f_unit.store( false , std::memory_order_relaxed );
  slot( k ) = std::move( o );
  f_count.store( k + 1 , std::memory_order_release );
  return( k );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// appends the order of the real tables, each entry rounded down to a
 /// multiple of 1 / scale (\f$ \pm\infty \f$ kept); returns its index

 std::size_t add_order( const std::vector< std::vector< double > > & tables ,
                        double scale ) {
  std::vector< std::vector< std::int32_t > > t( tables.size() );
  for( std::size_t i = 0 ; i < tables.size() ; ++i ) {
   t[ i ].resize( tables[ i ].size() );
   for( std::size_t r = 0 ; r < tables[ i ].size() ; ++r ) {
    const double x = std::floor( tables[ i ][ r ] * scale );
    t[ i ][ r ] = x >= double( cp_dead_end ) ? cp_dead_end
                  : x <= double( cp_minus_infinity ) ? cp_minus_infinity
                  : std::int32_t( x );
    }
   }
  return( add_order( std::move( t ) , scale ) );
  }

/*---------------------- METHODS FOR READING THE DATA ----------------------*/
 /// the number of the abstractions

 [[nodiscard]] std::size_t num_abstractions( void ) const noexcept {
  return( v_sizes.size() );
  }

 /// the number of the states of the abstraction i

 [[nodiscard]] std::uint64_t size( std::size_t i ) const {
  return( v_sizes[ i ] );
  }

 /// the number of the orders added so far

 [[nodiscard]] std::size_t num_orders( void ) const noexcept {
  return( f_count.load( std::memory_order_acquire ) );
  }

 /// the table of the abstraction i in the order k, empty if the order
 /// does not use the abstraction or if all its entries are 0

 [[nodiscard]] std::span< const std::int32_t > table( std::size_t k ,
                                                     std::size_t i ) const {
  const std::int32_t * t = slot( k )->tables[ i ];
  return( t ? std::span< const std::int32_t >( t , v_sizes[ i ] )
            : std::span< const std::int32_t >() );
  }

 /// the bytes of the tables stored, each counted once

 [[nodiscard]] std::size_t bytes( void ) const noexcept {
  return( f_bytes.load( std::memory_order_acquire ) );
  }

/*-------------------------------- LOOKUPS ---------------------------------*/
 /// writes into r[ i ] the abstract state of s in the abstraction i
 /** r has num_abstractions() entries. */

 void abstract_states( const State & s , std::span< std::uint64_t > r )
  const {
  if( f_batch )
   f_batch( s , r );
  else
   for( std::size_t i = 0 ; i < v_maps.size() ; ++i )
    r[ i ] = v_maps[ i ]( s );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the value at the abstract states r of the order of the tables, whose
 /// entries are the distances times scale [see add_order()]: \f$ +\infty
 /// \f$ for a dead end, \f$ -\infty \f$ if an entry is cp_minus_infinity

 [[nodiscard]] static double order_value(
  const std::vector< std::vector< std::int32_t > > & tables , double scale ,
  std::span< const std::uint64_t > r ) noexcept {
  std::int64_t sum = 0;
  bool minus = false;
  for( std::size_t i = 0 ; i < tables.size() ; ++i ) {
   if( tables[ i ].empty() )
    continue;
   const std::int32_t v = tables[ i ][ r[ i ] ];
   if( v == cp_dead_end )
    return( std::numeric_limits< double >::infinity() );
   if( v == cp_minus_infinity )
    minus = true;
   else
    sum += v;
   }
  return( minus ? -std::numeric_limits< double >::infinity()
                : double( sum ) / scale );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the value of the store at the abstract states r: the maximum over the
 /// orders, \f$ +\infty \f$ for a dead end, 0 without orders

 [[nodiscard]] double value_at( std::span< const std::uint64_t > r ) const
  noexcept {
  return( value_at( r , std::numeric_limits< double >::infinity() ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the value v of the store at the abstract states r if \f$ v \leq b \f$,
 /// otherwise a value in \f$ ( b , v ] \f$
 /** The orders are scanned until the sum of one exceeds b; in an order
  * whose entries are all \f$ \geq 0 \f$ (e.g., a saturated cost
  * partitioning under costs \f$ \geq 0 \f$) the sum stops as soon as it
  * exceeds b, its rest adding nothing negative. Both values are admissible
  * if v is, but the second depends on b. */

 [[nodiscard]] double value_at( std::span< const std::uint64_t > r ,
                                double b ) const noexcept {
  const std::size_t n = num_orders();
  double best = 0;
  for( std::size_t k = 0 ; k < n ; ++k ) {
   const Order & o = *slot( k );
   const std::int64_t cut = ! o.nonnegative ||
                            ! ( b * o.scale < double( cp_infinity ) )
                            ? cp_infinity
                            : std::int64_t( std::floor( b * o.scale ) );
   std::int64_t sum = 0;
   bool minus = false;
   for( std::uint32_t i : o.used ) {
    const std::int32_t v = o.tables[ i ][ r[ i ] ];
    if( v == cp_dead_end )
     return( std::numeric_limits< double >::infinity() );
    if( v == cp_minus_infinity )
     minus = true;
    else {
     sum += v;
     if( sum > cut )
      break;
     }
    }
   if( minus )
    continue;
   const double x = double( sum ) / o.scale;
   if( x > b )
    return( x );
   best = std::max( best , x );
   }
  return( best );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the value of the store at s [see value_at()]
 /** The abstract states go on the stack up to 64 abstractions, and in a
  * buffer of the thread beyond: no allocation once the buffer is grown. */

 [[nodiscard]] double value( const State & s ) const {
  return( value( s , std::numeric_limits< double >::infinity() ) );
  }

 /// the value of the store at s, cut above b [see value_at( r , b )]

 [[nodiscard]] double value( const State & s , double b ) const {
  std::uint64_t at[ 64 ];
  std::span< std::uint64_t > r( at , v_sizes.size() );
  if( v_sizes.size() > 64 ) {
   thread_local std::vector< std::uint64_t > big;
   if( big.size() < v_sizes.size() )
    big.resize( v_sizes.size() );
   r = std::span< std::uint64_t >( big.data() , v_sizes.size() );
   }
  abstract_states( s , r );
  return( value_at( r , b ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the heuristic of s in the cost type Cost: infinite_cost< Cost >() for
 /// a dead end, otherwise the value, rounded up when the costs are
 /// integral [see the class]

 template< class Cost = std::int64_t >
 [[nodiscard]] Cost heuristic( const State & s ) const {
  const double v = value( s );
  if( v == std::numeric_limits< double >::infinity() )
   return( infinite_cost< Cost >() );
  if( ! f_integral )
   return( Cost( v ) );
  if( f_unit.load( std::memory_order_relaxed ) )
   return( Cost( v ) );          // sums of integers, exact
  return( Cost( std::max( 0.0 , std::ceil( v - 1e-9 * ( 1 + v ) ) ) ) );
  }

 /// the heuristic of s

 [[nodiscard]] std::int64_t operator()( const State & s ) const {
  return( heuristic< std::int64_t >( s ) );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 /// an order
 struct Order {
  std::vector< const std::int32_t * > tables;  ///< by abstraction, or null
  std::vector< std::uint32_t > used;       ///< the nonnull tables
  double scale = 1;                        ///< entries per unit of cost
  bool nonnegative = true;                 ///< every entry >= 0
  };

 // the copy stored of the table t of the abstraction i, the one already
 // there if equal; under f_mutex
 const std::int32_t * share( std::size_t i ,
                             const std::vector< std::int32_t > & t ) {
  std::uint64_t h = 0x9E3779B97F4A7C15ull ^ t.size();
  for( std::int32_t x : t )
   h = ( h ^ std::uint32_t( x ) ) * 0x100000001B3ull;
  auto & pool = v_pool[ i ];
  const auto [ lo , hi ] = pool.equal_range( h );
  for( auto it = lo ; it != hi ; ++it )
   if( std::equal( t.begin() , t.end() , it->second.get() ) )
    return( it->second.get() );
  auto copy = std::make_unique< std::int32_t[] >( t.size() );
  std::copy( t.begin() , t.end() , copy.get() );
  const std::int32_t * p = copy.get();
  pool.emplace( h , std::move( copy ) );
  f_bytes.fetch_add( t.size() * sizeof( std::int32_t ) ,
                     std::memory_order_release );
  return( p );
  }

 static constexpr unsigned c_segments = 40;     ///< up to 2^40 orders

 // the slot of the order k, in the segment of 2^j slots, j = log2( k + 1 )
 std::unique_ptr< Order > & slot( std::size_t k ) const {
  const unsigned j = unsigned( std::bit_width( k + 1 ) ) - 1;
  const std::size_t i = k + 1 - ( std::size_t( 1 ) << j );
  if( ! a_segments[ j ] )
   a_segments[ j ].reset( new std::unique_ptr< Order >[ std::size_t( 1 ) <<
                                                        j ] );
  return( a_segments[ j ][ i ] );
  }

 std::vector< std::uint64_t > v_sizes;          ///< the abstract states
 std::vector< map_type > v_maps;                ///< the maps
 batch_type f_batch;                            ///< or all at once
 bool f_integral;                               ///< integral costs
 std::atomic< bool > f_unit{ true };            ///< every scale is 1
 std::atomic< std::size_t > f_count{ 0 };       ///< the orders
 std::mutex f_mutex;                            ///< for add_order()
 /// the tables stored for one abstraction, by the hash of their entries
 using Pool = std::unordered_multimap< std::uint64_t ,
                                      std::unique_ptr< std::int32_t[] > >;
 // an array, not a vector, since a vector of Pool needs Pool copyable
 // where its move constructor may throw
 std::unique_ptr< Pool[] > v_pool;              ///< by abstraction
 std::atomic< std::size_t > f_bytes{ 0 };       ///< their bytes
 mutable std::array< std::unique_ptr< std::unique_ptr< Order >[] > ,
                     c_segments > a_segments;   ///< the slots

 };  // end( class( CostPartitionStore ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS DiverseOrders --------------------------*/
/*--------------------------------------------------------------------------*/
/// the diverse orders of a store on sample states
/** Keeps the value of a CostPartitionStore at each of some sample states,
 * and adds a candidate order to the store only if its value exceeds that
 * of the store at some sample (the diversification of Seipp, Keller and
 * Helmert, JAIR 2020): an order that improves no sample is dropped. The
 * values at the samples are those of the orders added through this
 * object, or present when it was built; the abstract states of the
 * samples are computed once. Not to be shared by threads that add orders
 * through it at once. */

template< class State >
class DiverseOrders {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// the filter of the orders of store on the samples, which must outlive it

 DiverseOrders( CostPartitionStore< State > & store ,
                std::span< const State > samples )
  : p_store( &store ) , f_m( store.num_abstractions() ) ,
    v_at( samples.size() * f_m ) , v_best( samples.size() ) {
  for( std::size_t j = 0 ; j < samples.size() ; ++j ) {
   const std::span< std::uint64_t > r( v_at.data() + j * f_m , f_m );
   store.abstract_states( samples[ j ] , r );
   v_best[ j ] = store.value_at( r );
   }
  }

/*-------------------------------- FILTER ----------------------------------*/
 /// the number of the samples

 [[nodiscard]] std::size_t num_samples( void ) const noexcept {
  return( v_best.size() );
  }

 /// the value kept at the sample j

 [[nodiscard]] double value( std::size_t j ) const { return( v_best[ j ] ); }

 /// the number of the samples whose value the order of the tables, of
 /// the given scale, exceeds [see CostPartitionStore::add_order()]

 [[nodiscard]] std::size_t improves(
  const std::vector< std::vector< std::int32_t > > & tables ,
  double scale = 1 ) const {
  check( tables );
  std::size_t c = 0;
  for( std::size_t j = 0 ; j < v_best.size() ; ++j )
   if( CostPartitionStore< State >::order_value( tables , scale ,
                                                 sample( j ) ) >
       v_best[ j ] )
    ++c;
  return( c );
  }

 /// adds the order of the tables to the store if it improves some sample,
 /// and returns true if so

 bool add_if_improves( std::vector< std::vector< std::int32_t > > tables ,
                       double scale = 1 ) {
  if( improves( tables , scale ) == 0 )
   return( false );
  for( std::size_t j = 0 ; j < v_best.size() ; ++j )
   v_best[ j ] = std::max( v_best[ j ] ,
                           CostPartitionStore< State >::order_value(
                            tables , scale , sample( j ) ) );
  p_store->add_order( std::move( tables ) , scale );
  return( true );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 std::span< const std::uint64_t > sample( std::size_t j ) const {
  return( std::span< const std::uint64_t >( v_at.data() + j * f_m , f_m ) );
  }

 void check( const std::vector< std::vector< std::int32_t > > & t ) const {
  if( t.size() != f_m )
   throw( std::invalid_argument( "DiverseOrders: one table per "
                                 "abstraction" ) );
  for( std::size_t i = 0 ; i < f_m ; ++i )
   if( ! t[ i ].empty() && ( t[ i ].size() != p_store->size( i ) ) )
    throw( std::invalid_argument( "DiverseOrders: a table of the wrong "
                                  "size" ) );
  }

 CostPartitionStore< State > * p_store;         ///< the store
 std::size_t f_m;                               ///< the abstractions
 std::vector< std::uint64_t > v_at;             ///< by sample
 std::vector< double > v_best;                  ///< by sample

 };  // end( class( DiverseOrders ) )

/*--------------------------------------------------------------------------*/
/*------------------------- THE SEARCH OF THE ORDERS -----------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// the goal distance at a of s under the costs r, which then lose the
 /// saturated costs of s [see saturated_partition()]
 template< LabelledSpace S >
 [[nodiscard]] std::int64_t cp_saturate( const S & s ,
                                         std::vector< std::int64_t > & r ,
                                         std::uint64_t a )
 {
  const auto h = goal_distances( s , std::span< const std::int64_t >( r ) );
  const auto scf = saturated_costs( s , std::span< const std::int64_t >(
                                                                     h ) );
  for( std::size_t l = 0 ; l < r.size() ; ++l )
   if( r[ l ] < cp_infinity ) {
    if( scf[ l ] <= -cp_infinity )
     r[ l ] = cp_infinity;
    else
     r[ l ] -= scf[ l ];
    }
  return( h[ a ] );
  }

 /// the sum x + y of two values of orders, cp_infinity if one is
 /// \f$ +\infty \f$ (a dead end), otherwise -cp_infinity if one is
 /// \f$ -\infty \f$
 [[nodiscard]] inline std::int64_t cp_add( std::int64_t x , std::int64_t y )
  noexcept {
  if( ( x >= cp_infinity ) || ( y >= cp_infinity ) )
   return( cp_infinity );
  if( ( x <= -cp_infinity ) || ( y <= -cp_infinity ) )
   return( -cp_infinity );
  return( x + y );
  }

 /// the value at the abstract states at of the saturated cost partitioning
 /// of the positions from, from + 1, ... of order under the costs r, which
 /// it consumes; it stops at the first dead end
 template< LabelledSpace S >
 [[nodiscard]] std::int64_t cp_suffix_value(
  std::span< const S > s , std::span< const std::uint32_t > order ,
  std::size_t from , std::vector< std::int64_t > & r ,
  std::span< const std::uint64_t > at )
 {
  std::int64_t v = 0;
  for( std::size_t k = from ; k < order.size() ; ++k ) {
   v = cp_add( v , cp_saturate( s[ order[ k ] ] , r , at[ order[ k ] ] ) );
   if( v >= cp_infinity )
    break;
   }
  return( v );
  }

 }  // end( namespace detail )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the order of the spaces s that hill climbing reaches from order, on the
/// value of its saturated cost partitioning at the abstract states at
/// under cost
/** The neighbours of an order are those obtained by swapping two positions
 * i < j, scanned by increasing i and then j; the first neighbour of a
 * strictly larger value replaces the order, and the scan goes on from the
 * same pair, until a whole scan finds none, the value is \f$ +\infty \f$
 * (a dead end), steps neighbours are evaluated or seconds pass (0 for no
 * limit). The costs left by the positions before i are carried along the
 * scan, so that a neighbour costs the searches of the positions from i
 * on. The neighbours evaluated are added to *evaluated if not null. Throws
 * std::invalid_argument as saturated_partition() does. */

template< LabelledSpace S >
[[nodiscard]] std::vector< std::uint32_t > hill_climb_order(
 std::span< const S > s , std::vector< std::uint32_t > order ,
 std::span< const std::uint64_t > at , std::span< const std::int64_t > cost ,
 std::size_t steps = 0 , double seconds = 0 ,
 std::size_t * evaluated = nullptr )
{
 detail::cp_check_costs( cost , "hill_climb_order" );
 std::vector< char > seen( s.size() , 0 );
 for( std::uint32_t i : order ) {
  if( ( i >= s.size() ) || seen[ i ] )
   throw( std::invalid_argument( "hill_climb_order: bad order" ) );
  seen[ i ] = 1;
  }
 if( at.size() != s.size() )
  throw( std::invalid_argument( "hill_climb_order: one state per space" ) );
 const Stopwatch clock;
 const std::size_t n = order.size();
 std::size_t tried = 0;
 std::vector< std::int64_t > r( cost.begin() , cost.end() ) , rr;
 std::int64_t v = detail::cp_suffix_value( s ,
                                           std::span< const std::uint32_t >(
                                            order ) , 0 , r , at );
 const auto spent = [ & ]( void ) {
  return( ( ( steps > 0 ) && ( tried >= steps ) ) ||
          ( ( seconds > 0 ) && ( clock.seconds() >= seconds ) ) );
  };
 bool improved = v < cp_infinity;
 while( improved && ! spent() ) {
  improved = false;
  r.assign( cost.begin() , cost.end() );
  std::int64_t prefix = 0;
  for( std::size_t i = 0 ; ( i + 1 < n ) && ( v < cp_infinity ) &&
                           ! spent() ; ++i ) {
   for( std::size_t j = i + 1 ; ( j < n ) && ( v < cp_infinity ) &&
                               ! spent() ; ++j ) {
    std::swap( order[ i ] , order[ j ] );
    rr = r;
    const std::int64_t x = detail::cp_add( prefix ,
                            detail::cp_suffix_value(
                             s , std::span< const std::uint32_t >( order ) ,
                             i , rr , at ) );
    ++tried;
    if( x > v ) {
     v = x;
     improved = true;
     }
    else
     std::swap( order[ i ] , order[ j ] );
    }
   prefix = detail::cp_add( prefix , detail::cp_saturate(
                                      s[ order[ i ] ] , r ,
                                      at[ order[ i ] ] ) );
   }
  }
 if( evaluated )
  *evaluated += tried;
 return( order );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the options of diversify()

struct DiverseOrdersOptions {
 std::size_t samples = 1000;        ///< the sample states
 std::size_t max_orders = 0;        ///< the orders kept, 0 for no limit
 std::size_t max_candidates = 100;  ///< the orders tried after the first
 double max_time = 0;               ///< the seconds, 0 for no limit
 std::size_t max_bytes = 0;         ///< the bytes of the tables, 0 none
 std::size_t climb_steps = 0;       ///< neighbours per climb, 0 none
 double climb_time = 0;             ///< seconds per climb, 0 for none
 double scale = 1;                  ///< of the tables [see add_order()]
 std::uint64_t seed = 1;            ///< of the generator of the samples
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// what diversify() did

struct DiverseOrdersReport {
 std::size_t candidates = 0;        ///< the orders tried, the first too
 std::size_t kept = 0;              ///< the orders added to the store
 std::size_t climb_steps = 0;       ///< the neighbours evaluated
 std::size_t bytes = 0;             ///< the bytes that the store gained
 double seconds = 0;                ///< the time taken
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// adds to store diverse orders of the saturated cost partitionings of the
/// spaces s under cost (Seipp, Keller and Helmert, JAIR 2020)
/** The spaces are the abstractions of the store, in its order, already
 * built; diversify() builds none of them. The order of a state t is the
 * greedy order of the spaces at the abstract states of t, under the whole
 * costs [see greedy_order()], improved by hill_climb_order() within
 * options.climb_steps and options.climb_time. The first order is that of
 * init, added to the store if this is empty; then options.samples states
 * are drawn by sample( gen , h0 ), gen being a std::mt19937_64 of seed
 * options.seed and h0 the value of the first order at init (e.g., by
 * random_walk_state() of mean length walk_length( h0 , mean cost )), and
 * the order of a further state drawn in the same way is added only if it
 * raises the value of the store at some sample [see DiverseOrders] (the
 * first one too, if the store was not empty). The search stops after
 * options.max_candidates orders beyond the first, at options.max_orders
 * orders added, after options.max_time seconds, or at the first order
 * that improves a sample and whose tables with an entry other than 0,
 * not counting their sharing, would take the bytes that the store gains
 * beyond options.max_bytes (0 for no limit; the first order kept is added
 * whatever its bytes), and nothing is drawn if init is a dead end. An
 * order whose distances do not fit 32 bits is dropped. The tables enter
 * the store with options.scale, the costs being the real ones times it.
 * With options.max_time and options.climb_time 0 the orders added depend
 * only on the seed and the counts. Throws std::invalid_argument if s has
 * not the abstractions of the store, if a cost is negative, or if cost has
 * not the labels of a space. */

template< class State , LabelledSpace S , class Sample >
DiverseOrdersReport diversify( CostPartitionStore< State > & store ,
                               std::span< const S > s ,
                               std::span< const std::int64_t > cost ,
                               const State & init , Sample && sample ,
                               const DiverseOrdersOptions & options = {} )
{
 using Tables = std::vector< std::vector< std::int32_t > >;
 const std::size_t m = s.size();
 if( store.num_abstractions() != m )
  throw( std::invalid_argument( "diversify: one space per abstraction" ) );
 detail::cp_check_costs( cost , "diversify" );
 const Stopwatch clock;
 DiverseOrdersReport report;
 const std::size_t bytes0 = store.bytes();
 std::vector< std::vector< std::int64_t > > h( m ) , scf( m );
 for( std::size_t i = 0 ; i < m ; ++i ) {
  h[ i ] = goal_distances( s[ i ] , cost );
  scf[ i ] = saturated_costs( s[ i ] ,
                              std::span< const std::int64_t >( h[ i ] ) );
  }
 std::vector< std::uint64_t > at( m );
 // the tables of the order of t, none if they do not fit
 const auto candidate = [ & ]( const State & t ) {
  store.abstract_states( t , std::span< std::uint64_t >( at ) );
  const std::span< const std::uint64_t > a( at );
  auto o = greedy_order( std::span< const std::vector< std::int64_t > >( h ) ,
                         std::span< const std::vector< std::int64_t > >(
                          scf ) , a );
  o = hill_climb_order( s , std::move( o ) , a , cost , options.climb_steps ,
                        options.climb_time , &report.climb_steps );
  ++report.candidates;
  try {
   return( saturated_partition( s , std::span< const std::uint32_t >( o ) ,
                                cost ) );
   }
  catch( const std::overflow_error & ) {
   return( Tables() );
   }
  };
 // the bytes of the tables that the store keeps, those with an entry
 // other than 0, their sharing not counted
 const auto bytes = []( const Tables & t ) {
  std::size_t b = 0;
  for( const auto & x : t )
   if( std::ranges::any_of( x , []( std::int32_t v ) { return( v != 0 ); } ) )
    b += x.size() * sizeof( std::int32_t );
  return( b );
  };
 const auto spent = [ & ]( void ) {
  report.seconds = clock.seconds();
  return( ( ( options.max_orders > 0 ) &&
            ( report.kept >= options.max_orders ) ) ||
          ( ( options.max_time > 0 ) &&
            ( report.seconds >= options.max_time ) ) );
  };

 Tables first = candidate( init );
 if( first.empty() ) {
  report.seconds = clock.seconds();
  return( report );
  }
 store.abstract_states( init , std::span< std::uint64_t >( at ) );
 const double h0 = CostPartitionStore< State >::order_value(
                    first , options.scale ,
                    std::span< const std::uint64_t >( at ) );
 const bool pending = store.num_orders() > 0;
 if( ! pending ) {
  store.add_order( std::move( first ) , options.scale );
  report.bytes = store.bytes() - bytes0;
  ++report.kept;
  }
 if( ! std::isfinite( h0 ) || spent() || ( options.max_candidates == 0 &&
                                           ! pending ) )
  return( report );

 std::mt19937_64 gen( options.seed );
 std::vector< State > samples;
 samples.reserve( options.samples );
 for( std::size_t k = 0 ; k < options.samples ; ++k )
  samples.push_back( sample( gen , h0 ) );
 DiverseOrders< State > filter( store , std::span< const State >( samples ) );
 bool full = false;
 const auto offer = [ & ]( Tables && t ) {
  if( t.empty() || ( filter.improves( t , options.scale ) == 0 ) )
   return;
  const std::size_t b = bytes( t );
  if( ( options.max_bytes > 0 ) && ( report.kept > 0 ) &&
      ( report.bytes + b > options.max_bytes ) ) {
   full = true;
   return;
   }
  filter.add_if_improves( std::move( t ) , options.scale );
  report.bytes = store.bytes() - bytes0;
  ++report.kept;
  };
 if( pending )
  offer( std::move( first ) );
 for( std::size_t c = 0 ; ( c < options.max_candidates ) && ! full &&
                          ! spent() ; ++c )
  offer( candidate( sample( gen , h0 ) ) );
 report.seconds = clock.seconds();
 return( report );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS CostPartitionDomain ----------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// the heuristic of a store in the cost type of a Domain
 template< class State , class Cost >
 struct cp_lookup {
  const CostPartitionStore< State > * store;
  [[nodiscard]] Cost operator()( const State & s ) const {
   return( store->template heuristic< Cost >( s ) );
   }
  };

 /// holds the lookup before the PDBDomain that refers to it
 template< class State , class Cost >
 struct cp_lookup_holder {
  cp_lookup< State , Cost > f_lookup;
  };

 }  // end( namespace detail )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain whose heuristic is the maximum of its own and of a
/// CostPartitionStore, which proves the dead ends
/** A PDBDomain [see PermutationPDB.h] with the store as heuristic, plus
 * heuristic_or_dead() [see DeadEndDomain]: the successors that the store
 * proves dead ends are not generated. A*, IDA*, HDA* and the other
 * searches take it as any Domain. */

template< Domain D >
class CostPartitionDomain
 : private detail::cp_lookup_holder< state_t< D > , cost_t< D > > ,
   public PDBDomain< D , detail::cp_lookup< state_t< D > , cost_t< D > > > {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 using state_type = state_t< D >;                 ///< the state type
 using cost_type = cost_t< D >;                   ///< the cost type
 using Holder = detail::cp_lookup_holder< state_type , cost_type >;
 using Base = PDBDomain< D , detail::cp_lookup< state_type , cost_type > >;

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// constructor, taking the Domain and the store (which must outlive the
 /// CostPartitionDomain)

 CostPartitionDomain( const D & d , const CostPartitionStore< state_type > &
                      store )
  : Holder{ { &store } } , Base( d , this->f_lookup ) {}

 CostPartitionDomain( const CostPartitionDomain & x )
  : Holder{ x.f_lookup } , Base( x.domain() , this->f_lookup ) {}

/*------------------------- METHODS OF THE DOMAIN --------------------------*/

 [[nodiscard]] cost_type heuristic_or_dead( const state_type & s ) const {
  return( Base::heuristic( s ) );
  }

 template< class F >
 void for_each_successor( const state_type & s , cost_type h , F && f ) const
 {
  Base::for_each_successor( s , h , [ & ]( const state_type & t ,
                                           cost_type c , cost_type ht ) {
   if( ht != infinite_cost< cost_type >() )
    f( t , c , ht );
   } );
  }

 template< class F >
 void for_each_successor( const state_type & s , cost_type h ,
                          std::uint8_t op , F && f ) const
  requires OperatorDomain< D > {
  Base::for_each_successor( s , h , op , [ & ]( const state_type & t ,
                                                cost_type c , cost_type ht ,
                                                std::uint8_t o ) {
   if( ht != infinite_cost< cost_type >() )
    f( t , c , ht , o );
   } );
  }

 template< class F >
 void for_each_tree_successor( const state_type & s , cost_type h ,
                               std::uint8_t op , F && f ) const
  requires TreeOperatorDomain< D > {
  Base::for_each_tree_successor( s , h , op , [ & ]( const state_type & t ,
                                                     cost_type c ,
                                                     cost_type ht ,
                                                     std::uint8_t o ) {
   if( ht != infinite_cost< cost_type >() )
    f( t , c , ht , o );
   } );
  }

 };  // end( class( CostPartitionDomain ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_CostPartitioning */

/*--------------------------------------------------------------------------*/
/*---------------------- End File CostPartitioning.h -----------------------*/
/*--------------------------------------------------------------------------*/
