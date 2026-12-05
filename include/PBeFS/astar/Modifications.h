/*--------------------------------------------------------------------------*/
/*-------------------------- File Modifications.h --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the subject of an observable Domain (DynamicGraph, Grid),
 * by which it tells the incremental searches attached to it (LPAStar,
 * DStarLite, HDLPAStar, HDDStarLite) the events of core/ModelEvents.h,
 * through the subjects of ADS [see ADS/Modification.h], and for the
 * coalescing of those events within a batch.
 *
 * A Domain declares the events as the list DomainModifications and holds a
 * DomainSubject of the policy of ADS given as its parameter: with
 * ADS::NoObservers (the default) the subject is empty and every emission is
 * discarded at compile time, so that the Domain compiles to its code with
 * no observer; with ADS::Dynamic<> the searches are attached at run time by
 * subject().attach(), and each change costs a test of the mask of the kinds
 * wanted when nobody wants it.
 *
 * Within a batch of ADS (ADS::batch( d ), RAII) the events are collected
 * and sent at its end as their net effect, by the coalescing of
 * Ramalingam and Reps (TR 1087, 1992, p. 2) written on the coalescing by
 * key of ADS: the changes of one edge become one, from the cost before the
 * first to the cost after the last, typed by its net direction and dropped
 * if it changes nothing; a state blocked and freed, a goal added and
 * removed, cancel; the moves of the target become one, from the first
 * state to the last. The events keep the order of the first change of each
 * edge, state or goal.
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

#ifndef __PBeFS_Modifications
 #define __PBeFS_Modifications
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cstddef>

#include <cstdint>

#include <functional>

#include <optional>

#include <span>

#include <type_traits>

#include <variant>

#include <vector>

#include "PBeFS/core/ModelEvents.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------- THE SUBJECT OF A DOMAIN ----------------------*/
/*--------------------------------------------------------------------------*/
/// the subject of an observable Domain: that of the policy Obs of ADS
/// (ADS::NoObservers, ADS::Dynamic<>, ...) for the events L, held as a
/// member that a copy of the Domain does not carry over [see
/// ADS::mod::SubjectMember]

template< class Obs , class L >
using DomainSubject = ADS::mod::SubjectMember< Obs , L >;

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*----------------------- THE COALESCING OF A BATCH ------------------------*/
/*--------------------------------------------------------------------------*/

/// \cond

namespace ADS::mod
{

/// the net effect of a batch of the events of an observable Domain [see
/// Modifications.h], by coalesceByKey() in \f$ O( |B| ) \f$ expected
/// time: one change per edge, typed by its net direction, the states
/// blocked and freed and the goals added and removed cancelling in pairs,
/// one move of the target, the no-ops dropped, in the order of the first
/// event of each; a Rebuilt drops the events before it and comes first

template< class S , class C >
struct coalesce_traits< list<
 PBeFS_di_unipi_it::EdgeCostRaised< S , C > ,
 PBeFS_di_unipi_it::EdgeCostLowered< S , C > ,
 PBeFS_di_unipi_it::StateBlocked< S > , PBeFS_di_unipi_it::StateFreed< S > ,
 PBeFS_di_unipi_it::GoalAdded< S > , PBeFS_di_unipi_it::GoalRemoved< S > ,
 PBeFS_di_unipi_it::TargetMoved< S > , Rebuilt > > {

 using L = list< PBeFS_di_unipi_it::EdgeCostRaised< S , C > ,
                 PBeFS_di_unipi_it::EdgeCostLowered< S , C > ,
                 PBeFS_di_unipi_it::StateBlocked< S > ,
                 PBeFS_di_unipi_it::StateFreed< S > ,
                 PBeFS_di_unipi_it::GoalAdded< S > ,
                 PBeFS_di_unipi_it::GoalRemoved< S > ,
                 PBeFS_di_unipi_it::TargetMoved< S > , Rebuilt >;
 using Var = variant_t< L >;

 /// the key of an event: an edge (kind 0), a state (1), a goal (2) or the
 /// target (3)
 struct Key {
  int kind;                                      ///< the kind
  S a , b;                                       ///< the states
  bool operator==( const Key & ) const = default;
  };

 /// the hash of a key
 struct KeyHash {
  std::uint64_t operator()( const Key & k ) const {
   const std::size_t x = std::hash< S >()( k.a );
   return( std::uint64_t( k.kind ) * 0x9e3779b97f4a7c15ULL ^
           ( x ^ ( std::hash< S >()( k.b ) + 0x9e3779b97f4a7c15ULL +
                   ( x << 6 ) + ( x >> 2 ) ) ) );
   }
  };

 /// the key of the event x
 static Key key( const Var & x ) {
  return( std::visit( []< class E >( const E & e ) -> Key {
   using namespace PBeFS_di_unipi_it;
   if constexpr( std::is_same_v< E , StateBlocked< S > > ||
                 std::is_same_v< E , StateFreed< S > > )
    return( Key{ 1 , e.s , e.s } );
   else if constexpr( std::is_same_v< E , GoalAdded< S > > ||
                      std::is_same_v< E , GoalRemoved< S > > )
    return( Key{ 2 , e.t , e.t } );
   else if constexpr( std::is_same_v< E , TargetMoved< S > > )
    return( Key{ 3 , S() , S() } );
   else if constexpr( std::is_same_v< E , Rebuilt > )
    return( Key{ 4 , S() , S() } );
   else
    return( Key{ 0 , e.u , e.v } );
   } , x ) );
  }

 /// the net event of y, the net event of a key, followed by x, an event of
 /// the same key, or nothing if they cancel
 static std::optional< Var > compose( const Var & y , const Var & x ) {
  using namespace PBeFS_di_unipi_it;
  std::optional< Var > out;
  std::visit( [ & ]< class Y >( const Y & a ) {
   std::visit( [ & ]< class X >( const X & b ) {
    if constexpr( requires { a.from; a.u; } ) {
     if constexpr( requires { b.to; b.u; } )
      tell_edge( a.u , a.v , a.from , b.to , [ & ]( const auto & e ) {
       out.emplace( e );
       } );
     }
    else if constexpr( std::is_same_v< Y , TargetMoved< S > > ) {
     if constexpr( std::is_same_v< X , TargetMoved< S > > )
      if( ! ( a.from == b.to ) )
       out.emplace( TargetMoved< S >{ a.from , b.to } );
     }
    else if constexpr( std::is_same_v< Y , X > )
     out.emplace( a );                    // blocked twice, added twice
    } , x );
   } , y );
  return( out );
  }

 /// the net effect of the events B
 static std::vector< Var > coalesce( std::span< const Var > B ) {
  // a Rebuilt makes the events before it of no use
  std::size_t r = B.size();
  for( std::size_t i = B.size() ; i-- > 0 ; )
   if( std::holds_alternative< Rebuilt >( B[ i ] ) ) {
    r = i;
    break;
    }
  if( r == B.size() )
   return( coalesceByKey< L >( B , & key , & compose , KeyHash() ) );
  std::vector< Var > out{ Var( Rebuilt{} ) };
  for( auto & x : coalesceByKey< L >( B.subspan( r + 1 ) , & key ,
                                      & compose , KeyHash() ) )
   out.push_back( std::move( x ) );
  return( out );
  }

 };  // end( struct( coalesce_traits ) )

}  // end( namespace ADS::mod )

/// \endcond

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Modifications */

/*--------------------------------------------------------------------------*/
/*------------------------ End File Modifications.h ------------------------*/
/*--------------------------------------------------------------------------*/
