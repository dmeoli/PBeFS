/*--------------------------------------------------------------------------*/
/*-------------------------- File FactoredDomain.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the concept FactoredDomain, the description of a search
 * problem by finitely many variables with finite ranges and by operators
 * with a cost, a precondition and effects, as in the SAS+ formalism of
 * Bäckström and Nebel (1995), which the abstractions read: the projections
 * on a set of variables and the cost partitionings over them [see
 * CostPartitioning.h].
 *
 * A state s gives each variable v a value \f$ s[ v ] \in [ 0 , | D_v | )
 * \f$. A partial assignment p is a set of facts \f$ v = d \f$, at most one
 * for each variable, and s satisfies p if \f$ s[ v ] = d \f$ for each fact
 * of p. An operator o, of index \f$ o \in [ 0 , | O | ) \f$, which is also
 * its label, is applicable in s if s satisfies its precondition
 * \f$ pre( o ) \f$, and turns s into the state \f$ s' \f$ with \f$ s'[ v ]
 * = d \f$ for each fact \f$ v = d \f$ of its effects \f$ eff( o ) \f$ and
 * \f$ s'[ v ] = s[ v ] \f$ for the other variables, at the cost \f$ c( o )
 * \geq 0 \f$; s is a goal if it satisfies the goal \f$ s_\star \f$, a
 * partial assignment. Each of pre( o ) and eff( o ) lists a variable at
 * most once; a variable may have a fact in both, and a variable with a
 * fact \f$ v = d \f$ in eff( o ) and none in pre( o ) may have any value
 * before o, so that a projection on v has a transition of o from every
 * value of v to d, a self-loop from d itself.
 *
 * The reachable states are those that a sequence of operators reaches from
 * the initial state \f$ s_0 \f$. A component that prunes what no reachable
 * state touches (the abstract states that the image of \f$ s_0 \f$ does
 * not reach, the abstract states that break a mutex [see
 * MutexFactoredDomain]) gives an infinite heuristic to an unreachable state
 * whose image was pruned: the pruning must stay off when the heuristic is
 * evaluated on states that need not be reachable, e.g., on the
 * representatives of the orbits of a symmetry group, or on the states of a
 * backward search.
 *
 * The concept describes the problem and not its search: a type may be a
 * FactoredDomain and a Domain at once [see Domain.h], with the same
 * state_type, or be a view of a Domain that it does not search. The
 * conditional effects are an extension [see ConditionalFactoredDomain],
 * which the projections read and a component that does not handle them
 * refuses.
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

#ifndef __PBeFS_FactoredDomain
 #define __PBeFS_FactoredDomain
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>

#include <concepts>

#include <cstddef>

#include <cstdint>

#include <span>

#include <stdexcept>

#include <string_view>

#include <type_traits>

#include <vector>

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/// a fact \f$ v = d \f$ of a FactoredDomain

struct FactoredFact {
 std::uint32_t var;                     ///< the variable v
 std::uint32_t value;                   ///< its value d
 };

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONCEPTS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// a callable accepting a fact, used only to state the concepts
 struct fact_sink {
  void operator()( std::uint32_t , std::uint32_t ) const noexcept {}
  };

 /// a callable accepting a pair of facts, used only to state the concepts
 struct fact_pair_sink {
  void operator()( FactoredFact , FactoredFact ) const noexcept {}
  };

 /// a callable accepting a conditional effect, used only to state the
 /// concepts
 struct conditional_effect_sink {
  void operator()( std::uint32_t , std::uint32_t ,
                   std::span< const FactoredFact > ) const noexcept {}
  };

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/// a search problem described by variables and operators
/** A type D is a FactoredDomain if it provides:
 *
 * - the type state_type, the states, and the type cost_type, an integral
 *   type for the costs of the operators, which are \f$ \geq 0 \f$;
 *
 * - num_variables(), the number n of the variables, and range( v ), the
 *   number \f$ | D_v | \geq 1 \f$ of the values \f$ 0 , \ldots , | D_v | - 1
 *   \f$ of the variable v;
 *
 * - initial_state(), the initial state \f$ s_0 \f$;
 *
 * - value( s , v ), the value \f$ s[ v ] \f$ of the variable v in the
 *   state s [see factored_values() for the whole vector];
 *
 * - num_operators(), the number \f$ | O | \f$ of the operators, and
 *   operator_cost( o ), the cost \f$ c( o ) \f$ of the operator o;
 *
 * - for_each_precondition( o , f ) and for_each_effect( o , f ), which call
 *   f( v , d ) for each fact \f$ v = d \f$ of \f$ pre( o ) \f$ and of
 *   \f$ eff( o ) \f$, respectively;
 *
 * - for_each_goal_fact( f ), which calls f( v , d ) for each fact of the
 *   goal \f$ s_\star \f$.
 *
 * All of them are const and may be called by many threads at once.
 *
 * The costs are integral so that the goal distances, the saturated costs
 * and their differences are exact. A problem with real costs \f$ c( o )
 * \geq 0 \f$ is given through a view whose costs are
 * scaled_cost( \f$ c( o ) \f$ , k ) \f$ = \lfloor 2^k c( o ) \rfloor \f$:
 * a path costs at most \f$ 2^k \f$ times its real cost under them, and
 * so does any goal distance \f$ h' \f$ of an abstraction, whence
 * \f$ h' / 2^k \f$ is admissible for the real costs; the division by a
 * power of 2 is exact in floating point. The tables of such a view enter
 * a CostPartitionStore with scale \f$ 2^k \f$ and integral = false [see
 * CostPartitioning.h]. */

//! [heuristics-sig-factoreddomain]
template< class D >
concept FactoredDomain = requires( const D & d ,
                                   const typename D::state_type & s ,
                                   std::uint32_t v , std::uint32_t o ) {
 typename D::state_type;
 typename D::cost_type;
 requires std::is_integral_v< typename D::cost_type >;
 { d.num_variables() } -> std::convertible_to< std::size_t >;
 { d.initial_state() } -> std::convertible_to< typename D::state_type >;
 { d.range( v ) } -> std::convertible_to< std::size_t >;
 { d.value( s , v ) } -> std::convertible_to< std::uint32_t >;
 { d.num_operators() } -> std::convertible_to< std::size_t >;
 { d.operator_cost( o ) } -> std::convertible_to< typename D::cost_type >;
 d.for_each_precondition( o , detail::fact_sink{} );
 d.for_each_effect( o , detail::fact_sink{} );
 d.for_each_goal_fact( detail::fact_sink{} );
 };
//! [heuristics-sig-factoreddomain]

/*--------------------------------------------------------------------------*/
/// a FactoredDomain that also gives all the values of a state at once
/** values( s , x ) writes \f$ s[ v ] \f$ into x[ v ] for each variable v,
 * x having num_variables() entries: for a state packed in bits, one pass
 * instead of n calls of value(). */

template< class D >
concept BulkFactoredDomain = FactoredDomain< D > &&
 requires( const D & d , const typename D::state_type & s ,
           std::span< std::uint32_t > x ) {
  d.values( s , x );
  };

/*--------------------------------------------------------------------------*/
/// a FactoredDomain that stores its partial assignments contiguously
/** preconditions( o ) and effects( o ) return \f$ pre( o ) \f$ and
 * \f$ eff( o ) \f$ as spans of facts, which the builders of the
 * abstractions read in place of for_each_precondition() and
 * for_each_effect() [see for_each_pre() and for_each_eff()]. */

template< class D >
concept ContiguousFactoredDomain = FactoredDomain< D > &&
 requires( const D & d , std::uint32_t o ) {
  { d.preconditions( o ) } ->
   std::convertible_to< std::span< const FactoredFact > >;
  { d.effects( o ) } -> std::convertible_to< std::span< const FactoredFact > >;
  };

/*--------------------------------------------------------------------------*/
/// a FactoredDomain that knows pairs of facts never true together
/** for_each_mutex( f ) calls f( p , q ) for pairs of facts p , q, of two
 * distinct variables, that no reachable state satisfies together (a subset
 * of the mutexes, e.g., those of h^2). A projection, or a Cartesian
 * abstraction, may drop the abstract states that satisfy both facts of a
 * pair, and the transitions into them: no reachable state maps there, and
 * the caveat on the pruning in the file header applies. */

template< class D >
concept MutexFactoredDomain = FactoredDomain< D > &&
 requires( const D & d ) {
  d.for_each_mutex( detail::fact_pair_sink{} );
  };

/*--------------------------------------------------------------------------*/
/// a FactoredDomain whose operators have names
/** operator_name( o ) is a name of the operator o, for the plans and the
 * diagnostics only: no component depends on it. */

template< class D >
concept NamedFactoredDomain = FactoredDomain< D > &&
 requires( const D & d , std::uint32_t o ) {
  { d.operator_name( o ) } -> std::convertible_to< std::string_view >;
  };

/*--------------------------------------------------------------------------*/
/// a FactoredDomain whose operators may have conditional effects
/** for_each_conditional_effect( o , f ) calls f( v , d , c ) for each
 * conditional effect of o, which sets v to d in the state s where o is
 * applied if s satisfies the partial assignment c, and leaves v as it is
 * otherwise; for_each_effect( o , f ) gives the effects without a
 * condition. Every condition is read in s, before any change; if several
 * effects of o that hold in s set one variable, the last of them counts,
 * the effects of for_each_effect() coming before the conditional ones,
 * which come in the order of for_each_conditional_effect() (an effect
 * without a condition that must follow a conditional one is given as a
 * conditional effect with an empty c). has_conditional_effects() tells
 * whether some operator has one: the projections and the causal graph of
 * CostPartitioning.h read them, whereas a component that does not handle
 * them [e.g., the Cartesian abstractions of CartesianAbstraction.h]
 * throws std::invalid_argument on a D for which it is true, so that a
 * type with the extension serves it as long as its problem has no such
 * effect. */

template< class D >
concept ConditionalFactoredDomain = FactoredDomain< D > &&
 requires( const D & d , std::uint32_t o ) {
  { d.has_conditional_effects() } -> std::convertible_to< bool >;
  d.for_each_conditional_effect( o , detail::conditional_effect_sink{} );
  };

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// writes the values of the state s of d into x, of num_variables() entries
/** By values() if D is a BulkFactoredDomain, by value() otherwise. */

template< FactoredDomain D >
void factored_values( const D & d , const typename D::state_type & s ,
                      std::span< std::uint32_t > x )
{
 if constexpr( BulkFactoredDomain< D > )
  d.values( s , x );
 else
  for( std::uint32_t v = 0 ; v < x.size() ; ++v )
   x[ v ] = std::uint32_t( d.value( s , v ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// calls f( v , d ) for each fact of pre( o ), by the spans if any

template< FactoredDomain D , class F >
void for_each_pre( const D & d , std::uint32_t o , F && f )
{
 if constexpr( ContiguousFactoredDomain< D > ) {
  for( const FactoredFact & x : std::span< const FactoredFact >(
                                 d.preconditions( o ) ) )
   f( x.var , x.value );
  }
 else
  d.for_each_precondition( o , f );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// calls f( v , d ) for each fact of eff( o ), by the spans if any

template< FactoredDomain D , class F >
void for_each_eff( const D & d , std::uint32_t o , F && f )
{
 if constexpr( ContiguousFactoredDomain< D > ) {
  for( const FactoredFact & x : std::span< const FactoredFact >(
                                 d.effects( o ) ) )
   f( x.var , x.value );
  }
 else
  d.for_each_effect( o , f );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the values of the state s of d, as a vector of num_variables() entries

template< FactoredDomain D >
[[nodiscard]] std::vector< std::uint32_t > factored_values(
 const D & d , const typename D::state_type & s )
{
 std::vector< std::uint32_t > x( d.num_variables() );
 factored_values( d , s , std::span< std::uint32_t >( x ) );
 return( x );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the real cost c in units of \f$ 2^{-k} \f$, rounded down
/** The integral cost \f$ \lfloor 2^k c \rfloor \f$ of a view of a problem
 * with real costs [see FactoredDomain]. Throws std::invalid_argument if c
 * is negative or not finite, and std::overflow_error if the result does
 * not fit 62 bits. */

[[nodiscard]] inline std::int64_t scaled_cost( double c , unsigned k )
{
 if( ! ( c >= 0 ) || ! std::isfinite( c ) )
  throw( std::invalid_argument( "scaled_cost: a cost must be finite and "
                                "nonnegative" ) );
 const double x = std::floor( std::ldexp( c , int( k ) ) );
 if( x >= std::ldexp( 1.0 , 62 ) )
  throw( std::overflow_error( "scaled_cost: the cost does not fit" ) );
 return( std::int64_t( x ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if the problem of d has some conditional effect

template< FactoredDomain D >
[[nodiscard]] bool has_conditional_effects( const D & d )
{
 if constexpr( ConditionalFactoredDomain< D > )
  return( bool( d.has_conditional_effects() ) );
 static_cast< void >( d );
 return( false );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_FactoredDomain */

/*--------------------------------------------------------------------------*/
/*----------------------- End File FactoredDomain.h ------------------------*/
/*--------------------------------------------------------------------------*/
