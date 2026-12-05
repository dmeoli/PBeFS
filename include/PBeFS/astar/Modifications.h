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
 * Ramalingam and Reps (TR 1087, 1992, p. 2) within each maximal run of
 * events that commute [see domain_commutes_v]: in a run, the changes of
 * one edge become one, from the cost before the first to the cost after
 * the last, typed by its net direction and dropped if it changes nothing;
 * a state blocked and freed, a goal added and removed, cancel; the moves
 * of the target become one, from the first state to the last. The events
 * of a run keep the order of the first change of each edge, state or goal,
 * and the runs the order in which they were told, so that a change of an
 * edge told after a change of a goal or a move of the target is not merged
 * with one told before it.
 *
 * An EventLog is the same coalescing kept online by one consumer: an
 * observer attached to the subject of a Domain, which hands the net
 * changes of the edges and of the goals since its last call to the
 * take_events() of an incremental search [see EventSource], so that a
 * Domain with no observer keeps no record of its changes.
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
/*---------------------- THE COMMUTATION OF THE EVENTS ---------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// the part of a Domain that an event of the kind E changes: 0 an edge,
 /// 1 a state, 2 a goal, 3 the target, 4 anything (ADS::mod::Rebuilt)
 template< class E >
 inline constexpr int domain_part_v = 4;

 template< class S , class C >
 inline constexpr int domain_part_v< EdgeCostRaised< S , C > > = 0;

 template< class S , class C >
 inline constexpr int domain_part_v< EdgeCostLowered< S , C > > = 0;

 template< class S >
 inline constexpr int domain_part_v< StateBlocked< S > > = 1;

 template< class S >
 inline constexpr int domain_part_v< StateFreed< S > > = 1;

 template< class S >
 inline constexpr int domain_part_v< GoalAdded< S > > = 2;

 template< class S >
 inline constexpr int domain_part_v< GoalRemoved< S > > = 2;

 template< class S >
 inline constexpr int domain_part_v< TargetMoved< S > > = 3;

 }  // end( namespace detail )

/// whether two events of a Domain, of the kinds X and Y and of different
/// keys, give the same result to every incremental search in either order
/** True for the changes of the edges among themselves, of the goals among
 * themselves and for the moves of the target (which compose), and for a
 * state blocked or freed with any event, since no search reads it and its
 * edges are told apart; false for an edge with a goal or a move, since
 * HDLPAStar applies them later and on different workers, for a goal with
 * a move, which DStarLite turns into a goal removed and one added, and
 * for ADS::mod::Rebuilt with anything. It is the trait by which the
 * events are consolidated [see CommutingRuns], written as the strictest
 * consumer (HDLPAStar) needs it. */

template< class X , class Y >
struct domain_commutes : std::bool_constant<
 ( detail::domain_part_v< X > != 4 ) && ( detail::domain_part_v< Y > != 4 )
 && ( ( detail::domain_part_v< X > == 1 ) ||
      ( detail::domain_part_v< Y > == 1 ) ||
      ( detail::domain_part_v< X > == detail::domain_part_v< Y > ) ) > {};

/// the value of domain_commutes

template< class X , class Y >
inline constexpr bool domain_commutes_v = domain_commutes< X , Y >::value;

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*----------------------- THE COALESCING OF A BATCH ------------------------*/
/*--------------------------------------------------------------------------*/

/// \cond

namespace ADS::mod
{

/// the net effect of a batch of the events of an observable Domain [see
/// Modifications.h], by a Pending of ADS in \f$ O( |B| ) \f$ expected
/// time: within each maximal run of events that commute [see
/// domain_commutes], one change per edge, typed by its net direction, the
/// states blocked and freed and the goals added and removed cancelling in
/// pairs, one move of the target, the no-ops dropped, in the order of the
/// first event of each, and the runs in their order; a Rebuilt drops the
/// events before it and comes first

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

 /// the key of an event as a functor
 struct KeyOf {
  Key operator()( const Var & x ) const { return( key( x ) ); }
  };

 /// the composition of two events of a key as a functor
 struct Compose {
  std::optional< Var > operator()( const Var & y , const Var & x ) const {
   return( compose( y , x ) );
   }
  };

 /// the key of an event within its run of events that commute
 using Runs = PBeFS_di_unipi_it::CommutingRuns< L , Key , KeyOf , KeyHash ,
                                         PBeFS_di_unipi_it::domain_commutes >;

 /// the events consolidated as they arrive, within the runs
 using Net = Pending< L , Runs , Compose , typename Runs::Hash >;

 /// the net effect of the events B: a Rebuilt drops the events before it
 /// and comes first, the others are consolidated within their runs

 static std::vector< Var > coalesce( std::span< const Var > B ) {
  std::size_t r = B.size();
  for( std::size_t i = B.size() ; i-- > 0 ; )
   if( std::holds_alternative< Rebuilt >( B[ i ] ) ) {
    r = i;
    break;
    }
  std::vector< Var > out;
  if( r < B.size() )
   out.emplace_back( Rebuilt{} );
  Net net;
  for( std::size_t i = r < B.size() ? r + 1 : 0 ; i < B.size() ; ++i )
   net.push( B[ i ] );
  const auto x = net.take();
  out.insert( out.end() , x.begin() , x.end() );
  return( out );
  }

 };  // end( struct( coalesce_traits ) )

}  // end( namespace ADS::mod )

/// \endcond

/*--------------------------------------------------------------------------*/
/*-------------------------- THE LOG OF A CONSUMER -------------------------*/
/*--------------------------------------------------------------------------*/

namespace PBeFS_di_unipi_it
{

/// the changes of the edges and of the goals of the observable Domain D
/// since the last call, kept by one consumer
/** An observer attached to the subject of D (whose policy must allow it,
 * e.g., ADS::Dynamic<>) at its construction and detached at its
 * destruction, which keeps the changes of the edges and of the goals as
 * they arrive, consolidated as within a batch [see the coalescing above]:
 * those of one edge or of one goal are merged only between two events that
 * do not commute with them, so that a change of an edge told after the
 * change of a goal stays after it. drain_events( f ) calls f with an
 * EdgeCostChanged or a GoalChanged for each net change, in that order, and
 * forgets them; it is the source of the take_events() of the incremental
 * searches [see EventSource]. The log is the queue of its consumer, not of
 * the Domain: a Domain with no observer keeps no record of its changes, and
 * two searches that take the events of one Domain hold a log each. The
 * states blocked and freed, the moves of the target and ADS::mod::Rebuilt
 * are not kept: a search that must see them is attached to the subject
 * itself. D must outlive the log, which is neither copied nor moved. */

template< class D >
class EventLog {

 public:

 using state_type = typename D::state_type;            ///< the state type
 using cost_type = typename D::cost_type;              ///< the cost type

 /// constructor, attaching the log to the subject of d

 explicit EventLog( D & d ) : f_d( d ) , f_id( d.subject().attach( *this ) )
 {}

 EventLog( const EventLog & ) = delete;
 EventLog & operator=( const EventLog & ) = delete;

 /// destructor, detaching the log

 ~EventLog() { f_d.subject().detach( f_id ); }

 /// a rise of the cost of an edge, kept

 void on( const EdgeCostRaised< state_type , cost_type > & e ) {
  f_net.push( Var( e ) );
  }

 /// a fall of the cost of an edge, kept

 void on( const EdgeCostLowered< state_type , cost_type > & e ) {
  f_net.push( Var( e ) );
  }

 /// a goal added, kept

 void on( const GoalAdded< state_type > & e ) { f_net.push( Var( e ) ); }

 /// a goal removed, kept

 void on( const GoalRemoved< state_type > & e ) { f_net.push( Var( e ) ); }

 /// calls f( EdgeCostChanged ) or f( GoalChanged ) for each net change
 /// since the last call, in their order, and forgets them

 template< class F >
 void drain_events( F && f ) {
  for( const Var & x : f_net.take() )
   std::visit( [ & ]< class E >( const E & e ) {
    if constexpr( std::is_base_of_v< EdgeCostChanged< state_type ,
                                                      cost_type > , E > )
     f( static_cast< const EdgeCostChanged< state_type , cost_type > & >(
                                                                     e ) );
    else if constexpr( std::is_base_of_v< GoalChanged< state_type > , E > )
     f( static_cast< const GoalChanged< state_type > & >( e ) );
    } , x );
  }

 /// whether no change is kept

 [[nodiscard]] bool empty( void ) const { return( f_net.empty() ); }

 private:

 using Traits = ADS::mod::coalesce_traits< DomainModifications< state_type ,
                                                               cost_type > >;
 using Var = typename Traits::Var;

 D & f_d;                                        ///< the Domain
 typename Traits::Net f_net;                     ///< the changes kept
 int f_id;                                       ///< the attachment

 };  // end( class( EventLog ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Modifications */

/*--------------------------------------------------------------------------*/
/*------------------------ End File Modifications.h ------------------------*/
/*--------------------------------------------------------------------------*/
