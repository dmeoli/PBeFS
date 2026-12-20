/*--------------------------------------------------------------------------*/
/*------------------------------ File Value.h ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the values of the searches of both families: the sense
 * of an optimization, the traits ValueTraits of a type of values (its
 * infinity, the value of no solution, the tolerance on a gap and the test
 * of a plunge) and the concepts SearchValue, the values a best-first
 * search orders, and SignedSearchValue, those of a branch-and-bound, which
 * are negated to turn a maximization into a minimization. A type of values
 * specializes BBValueTraits, the name it has had since the B&B, which
 * ValueTraits reads; BBValue is the name of SignedSearchValue in the B&B.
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

#ifndef __PBeFS_Value
 #define __PBeFS_Value
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <cmath>

#include <concepts>

#include <limits>

#include <type_traits>

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the sense of the optimization
enum class Sense {
 minimize ,     ///< the least value is sought
 maximize       ///< the largest value is sought
 };

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS BBValueTraits ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the traits of the values V of a search, which a caller specializes
/** infinity() is the infinite value, or the largest one if V has no infinite
 * one (whose opposite is then the least infinite value), none() the value
 * of a Solution with no feasible value (a quiet NaN, or infinity() if V has
 * none), and tolerance( z , a , r ) is \f$ \max \{ a , r |z| \} \f$, rounded
 * down for an integer type. within( b , l , z , g ) tells whether a bound
 * \f$ b \f$ is at most \f$ l + \gamma ( z - l ) \f$, false if \f$ l \f$ is
 * not finite, computed in V for a floating point type and in long double
 * for an integer one, which cannot overflow. A caller with another type of
 * values (e.g., the rationals of an exact arithmetic) specializes the
 * class with the same members [see ValueTraits]. */

template< class V >
struct BBValueTraits {

 static_assert( std::is_arithmetic_v< V > && std::is_signed_v< V > ,
                "BBValueTraits: specialize it for a type that is not a "
                "signed arithmetic one" );

 /// the infinite value
 [[nodiscard]] static constexpr V infinity( void ) noexcept {
  if constexpr( std::numeric_limits< V >::has_infinity )
   return( std::numeric_limits< V >::infinity() );
  else
   return( std::numeric_limits< V >::max() );
  }

 /// the value of a Solution with no feasible value
 [[nodiscard]] static constexpr V none( void ) noexcept {
  if constexpr( std::numeric_limits< V >::has_quiet_NaN )
   return( std::numeric_limits< V >::quiet_NaN() );
  else
   return( infinity() );
  }

 /// true if v is finite
 [[nodiscard]] static constexpr bool finite( V v ) noexcept {
  return( ( v > - infinity() ) && ( v < infinity() ) );
  }

 /// the tolerance on the gap of the finite incumbent z, by the absolute
 /// tolerance a and the relative one r
 [[nodiscard]] static V tolerance( V z , V a , double r ) noexcept {
  if constexpr( std::is_floating_point_v< V > )
   return( std::max( a , V( r * std::abs( z ) ) ) );
  else {
   using L = long double;
   return( std::max( a , V( std::floor( L( r ) * std::abs( L( z ) ) ) ) ) );
   }
  }

 /// true if b is at most l + g ( z - l ), z being finite
 [[nodiscard]] static bool within( V b , V l , V z , double g ) noexcept {
  if( ! finite( l ) )
   return( false );
  if constexpr( std::is_floating_point_v< V > )
   return( b <= l + g * ( z - l ) );
  else {
   using L = long double;
   return( L( b ) <= L( l ) + L( g ) * ( L( z ) - L( l ) ) );
   }
  }

 };  // end( struct( BBValueTraits ) )

/*--------------------------------------------------------------------------*/
/// the traits of the values V of a search of either family, read from
/// BBValueTraits< V >, so that a type specializes the traits in one place,
/// BBValueTraits, and the searches of both families read them here

template< class V >
struct ValueTraits : BBValueTraits< V > {};

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONCEPTS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// a type of values that a best-first search orders: totally ordered and
/// copyable (the costs of A* may be unsigned, so that its infinity is that
/// of infinite_cost() and not of ValueTraits)

template< class V >
concept SearchValue = std::totally_ordered< V > && std::copyable< V >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a type of values of a branch-and-bound: signed, totally ordered, made
/// from an int, and with its ValueTraits

template< class V >
concept SignedSearchValue = SearchValue< V > &&
 std::constructible_from< V , int > &&
 requires( const V & a , double r ) {
  { - a } -> std::convertible_to< V >;
  { a - a } -> std::convertible_to< V >;
  { ValueTraits< V >::infinity() } -> std::convertible_to< V >;
  { ValueTraits< V >::none() } -> std::convertible_to< V >;
  { ValueTraits< V >::finite( a ) } -> std::convertible_to< bool >;
  { ValueTraits< V >::tolerance( a , a , r ) } -> std::convertible_to< V >;
  { ValueTraits< V >::within( a , a , a , r ) }
   -> std::convertible_to< bool >;
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a type of values of a branch-and-bound [see SignedSearchValue]

template< class V >
concept BBValue = SignedSearchValue< V >;

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Value */

/*--------------------------------------------------------------------------*/
/*---------------------------- End File Value.h ----------------------------*/
/*--------------------------------------------------------------------------*/
