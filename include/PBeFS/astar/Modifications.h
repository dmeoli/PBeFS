/*--------------------------------------------------------------------------*/
/*-------------------------- File Modifications.h --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the typed modifications of a Domain whose costs change:
 * the events by which an observable Domain (DynamicGraph, Grid) tells the
 * incremental searches attached to it (LPAStar, DStarLite, HDLPAStar,
 * HDDStarLite) what changed, through the subjects of ADS [see
 * ADS/Modification.h], and their coalescing within a batch.
 *
 * The events are those of the event model of an incremental search:
 * EdgeCostRaised and EdgeCostLowered, the change of the cost of an edge
 * \f$ ( u , v ) \f$ from \f$ \mathit{from} \f$ to \f$ \mathit{to} \f$ (an
 * absent edge costing \f$ \infty \f$), whose type says the direction, so
 * that a search compiles the repair of each direction apart (a decrease in
 * \f$ O( 1 ) \f$, an increase only on the edge of the parent [see figure 7
 * of Koenig, Likhachev and Furcy, AIJ 2004]); StateBlocked and StateFreed,
 * told together with the changes of the edges into and out of the state,
 * which are those that a search repairs; GoalAdded and GoalRemoved; and
 * TargetMoved, the state of the robot moved from \f$ a \f$ to \f$ b \f$,
 * i.e., the target of the search backward of D* Lite, which adds
 * \f$ h( a , b ) \f$ to \f$ k_m \f$ [see DStarLite]. A Domain declares them
 * as the list DomainModifications, and holds a DomainSubject of the policy
 * of ADS given as its parameter: with ADS::NoObservers (the default) the
 * subject is empty and every emission is discarded at compile time, so that
 * the Domain compiles to its code with no observer; with ADS::Dynamic<> the
 * searches are attached at run time by subject().attach(), and each change
 * costs a test of the mask of the kinds wanted when nobody wants it.
 *
 * Within a batch of ADS (ADS::batch( d ), RAII) the events are collected
 * and sent at its end as their net effect, by the coalescing of
 * Ramalingam and Reps (TR 1087, 1992, p. 2): the changes of one edge
 * become one, from the cost before the first to the cost after the last,
 * typed by its net direction and dropped if it changes nothing; a state
 * blocked and freed, a goal added and removed, cancel; the moves of the
 * target become one, from the first state to the last. The events keep the
 * order of the first change of each edge, state or goal.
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

#include <functional>

#include <optional>

#include <span>

#include <unordered_map>

#include <utility>

#include <variant>

#include <vector>

#include "ADS/Modification.h"

#include "PBeFS/astar/Domain.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- EVENTS ---------------------------------*/
/*--------------------------------------------------------------------------*/
/// the cost of the edge ( u , v ) rose from from to to [see EdgeCostChanged]

template< class State , class Cost >
struct EdgeCostRaised : EdgeCostChanged< State , Cost > {
 static constexpr unsigned effects = ADS::mod::effect::up;  ///< a rise
 static constexpr ADS::mod::Role role = ADS::mod::Role::Change;
 };

/// the cost of the edge ( u , v ) fell from from to to [see EdgeCostChanged]

template< class State , class Cost >
struct EdgeCostLowered : EdgeCostChanged< State , Cost > {
 static constexpr unsigned effects = ADS::mod::effect::down;  ///< a fall
 static constexpr ADS::mod::Role role = ADS::mod::Role::Change;
 };

/// the state s blocked: the edges into it and out of it are absent, and
/// told as EdgeCostRaised to \f$ \infty \f$

template< class State >
struct StateBlocked {
 static constexpr unsigned effects = ADS::mod::effect::up;  ///< costs rise
 static constexpr ADS::mod::Role role = ADS::mod::Role::Other;
 State s;                                         ///< the state
 };

/// the state s freed: its edges are back, told as EdgeCostLowered

template< class State >
struct StateFreed {
 static constexpr unsigned effects = ADS::mod::effect::down;  ///< they fall
 static constexpr ADS::mod::Role role = ADS::mod::Role::Other;
 State s;                                         ///< the state
 };

/// the state t became a goal [see GoalChanged]

template< class State >
struct GoalAdded : GoalChanged< State > {
 static constexpr unsigned effects = ADS::mod::effect::down;  ///< d may fall
 static constexpr ADS::mod::Role role = ADS::mod::Role::Other;
 };

/// the state t stopped being a goal [see GoalChanged]

template< class State >
struct GoalRemoved : GoalChanged< State > {
 static constexpr unsigned effects = ADS::mod::effect::up;  ///< d may rise
 static constexpr ADS::mod::Role role = ADS::mod::Role::Other;
 };

/// the robot moved from the state from to the state to: the start of the
/// Domain, the target of the search backward of D* Lite

template< class State >
struct TargetMoved {
 static constexpr unsigned effects = ADS::mod::effect::up |
                                     ADS::mod::effect::down;  ///< either
 static constexpr ADS::mod::Role role = ADS::mod::Role::Other;
 State from;                                      ///< the state before
 State to;                                        ///< the state after
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the events of an observable Domain of states State and costs Cost

template< class State , class Cost >
using DomainModifications = ADS::mod::list<
 EdgeCostRaised< State , Cost > , EdgeCostLowered< State , Cost > ,
 StateBlocked< State > , StateFreed< State > , GoalAdded< State > ,
 GoalRemoved< State > , TargetMoved< State > >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the change of the edge ( u , v ) from from to to, typed by its
/// direction, given to tell( e ) if it changes something

template< class State , class Cost , class F >
void tell_edge( const State & u , const State & v , Cost from , Cost to ,
                F && tell )
{
 if( to > from )
  tell( EdgeCostRaised< State , Cost >{ { u , v , from , to } } );
 else
  if( to < from )
   tell( EdgeCostLowered< State , Cost >{ { u , v , from , to } } );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS DomainSubject --------------------------*/
/*--------------------------------------------------------------------------*/
/// the subject of an observable Domain: that of the policy Obs of ADS
/// (ADS::NoObservers, ADS::Dynamic<>, ...) for the events L
/** A copy of a Domain has no observer: copying or assigning the
 * DomainSubject leaves the subject of the copy as built, so that a Domain
 * with a subject can be returned and copied as one without. tell( e )
 * sends e only if some observer may want it (at compile time) and wants
 * it (at run time), or collects it in an open batch. */

template< class Obs , class L >
class DomainSubject {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 using Subject = typename Obs::template bind< L >;   ///< of the policy

 /// whether someone may want E, at compile time
 template< class E >
 static constexpr bool listened = Subject::template listened< E >;

 /// an empty subject
 DomainSubject( void ) = default;

 /// an empty subject: the observers are not copied
 DomainSubject( const DomainSubject & ) noexcept {}

 /// leaves the observers as they are
 DomainSubject & operator=( const DomainSubject & ) noexcept {
  return( *this );
  }

 /// the subject, to attach the observers and for ADS::batch()
 [[nodiscard]] Subject & subject( void ) noexcept { return( f_s ); }

 /// the subject
 [[nodiscard]] const Subject & subject( void ) const noexcept {
  return( f_s );
  }

 /// whether someone wants E now, or a batch is open: an event costs no
 /// more than this test when nobody wants it
 template< class E >
 [[nodiscard]] bool wants( void ) const {
  if constexpr( listened< E > )
   return( ( f_s.depth() > 0 ) || f_s.template live< E >() );
  else
   return( false );
  }

 /// sends e to whom wants it, or collects it in an open batch
 template< class E >
 void tell( const E & e ) {
  if constexpr( listened< E > )
   f_s.emit( e );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 ADS_NO_UNIQUE_ADDRESS Subject f_s;                    ///< the subject

 };  // end( class( DomainSubject ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*----------------------- THE COALESCING OF A BATCH ------------------------*/
/*--------------------------------------------------------------------------*/

/// \cond

namespace ADS::mod
{

/// the net effect of a batch of the events of an observable Domain [see
/// Modifications.h], in \f$ O( |B| ) \f$ expected time: one change per
/// edge, typed by its net direction, the states blocked and freed and the
/// goals added and removed cancelling in pairs, one move of the target,
/// the no-ops dropped, in the order of the first event of each

template< class S , class C >
struct coalesce_traits< list<
 PBeFS_di_unipi_it::EdgeCostRaised< S , C > ,
 PBeFS_di_unipi_it::EdgeCostLowered< S , C > ,
 PBeFS_di_unipi_it::StateBlocked< S > , PBeFS_di_unipi_it::StateFreed< S > ,
 PBeFS_di_unipi_it::GoalAdded< S > , PBeFS_di_unipi_it::GoalRemoved< S > ,
 PBeFS_di_unipi_it::TargetMoved< S > > > {

 using L = list< PBeFS_di_unipi_it::EdgeCostRaised< S , C > ,
                 PBeFS_di_unipi_it::EdgeCostLowered< S , C > ,
                 PBeFS_di_unipi_it::StateBlocked< S > ,
                 PBeFS_di_unipi_it::StateFreed< S > ,
                 PBeFS_di_unipi_it::GoalAdded< S > ,
                 PBeFS_di_unipi_it::GoalRemoved< S > ,
                 PBeFS_di_unipi_it::TargetMoved< S > >;
 using Var = variant_t< L >;

 /// the net effect of the events B
 static std::vector< Var > coalesce( std::span< const Var > B ) {
  struct Hash {
   std::size_t operator()( const std::pair< S , S > & e ) const {
    const std::size_t a = std::hash< S >()( e.first );
    return( a ^ ( std::hash< S >()( e.second ) + 0x9e3779b97f4a7c15ULL +
                  ( a << 6 ) + ( a >> 2 ) ) );
    }
   };
  // the kind (0 an edge, 1 a state, 2 a goal, 3 the target) and the
  // record of each first event, in their order
  struct Edge { S u , v; C from , to; };
  struct Flag { S s; bool before , after; };
  std::vector< std::pair< int , std::size_t > > order;
  std::vector< Edge > edges;
  std::vector< Flag > states , goals;
  std::optional< std::pair< S , S > > target;
  std::unordered_map< std::pair< S , S > , std::size_t , Hash > ei;
  std::unordered_map< S , std::size_t > si , gi;
  const auto edge = [ & ]( const auto & e ) {
   const auto [ it , fresh ] = ei.try_emplace( { e.u , e.v } , edges.size() );
   if( fresh ) {
    order.emplace_back( 0 , edges.size() );
    edges.push_back( { e.u , e.v , e.from , e.to } );
    }
   else
    edges[ it->second ].to = e.to;
   };
  const auto flag = [ & ]( auto & map , auto & recs , int kind ,
                           const S & s , bool now ) {
   const auto [ it , fresh ] = map.try_emplace( s , recs.size() );
   if( fresh ) {
    order.emplace_back( kind , recs.size() );
    recs.push_back( { s , ! now , now } );
    }
   else
    recs[ it->second ].after = now;
   };
  for( const Var & x : B )
   std::visit( [ & ]< class E >( const E & e ) {
    using namespace PBeFS_di_unipi_it;
    if constexpr( std::is_same_v< E , EdgeCostRaised< S , C > > ||
                  std::is_same_v< E , EdgeCostLowered< S , C > > )
     edge( e );
    else if constexpr( std::is_same_v< E , StateBlocked< S > > )
     flag( si , states , 1 , e.s , true );
    else if constexpr( std::is_same_v< E , StateFreed< S > > )
     flag( si , states , 1 , e.s , false );
    else if constexpr( std::is_same_v< E , GoalAdded< S > > )
     flag( gi , goals , 2 , e.t , true );
    else if constexpr( std::is_same_v< E , GoalRemoved< S > > )
     flag( gi , goals , 2 , e.t , false );
    else {
     if( ! target ) {
      order.emplace_back( 3 , 0 );
      target.emplace( e.from , e.to );
      }
     else
      target->second = e.to;
     }
    } , x );
  std::vector< Var > out;
  out.reserve( order.size() );
  for( const auto & [ kind , i ] : order ) {
   using namespace PBeFS_di_unipi_it;
   switch( kind ) {
    case( 0 ): {
     const Edge & e = edges[ i ];
     tell_edge( e.u , e.v , e.from , e.to , [ & ]( const auto & y ) {
      out.emplace_back( y );
      } );
     break;
     }
    case( 1 ):
     if( states[ i ].before != states[ i ].after ) {
      if( states[ i ].after )
       out.emplace_back( StateBlocked< S >{ states[ i ].s } );
      else
       out.emplace_back( StateFreed< S >{ states[ i ].s } );
      }
     break;
    case( 2 ):
     if( goals[ i ].before != goals[ i ].after ) {
      if( goals[ i ].after )
       out.emplace_back( GoalAdded< S >{ { goals[ i ].s , true } } );
      else
       out.emplace_back( GoalRemoved< S >{ { goals[ i ].s , false } } );
      }
     break;
    default:
     if( ! ( target->first == target->second ) )
      out.emplace_back( TargetMoved< S >{ target->first ,
                                          target->second } );
    }
   }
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
