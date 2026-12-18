/*--------------------------------------------------------------------------*/
/*-------------------------- File ModelEvents.h ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the events by which a model tells the searches attached
 * to it what changed: the changes of a Domain whose costs change, which
 * the incremental searches of A* repair [see LPAStar, HDLPAStar], and the
 * classification of an event by what it does to a search, which the
 * repairs of A* and of the Branch-and-Bound (B&B) read [see
 * BBModifications.h].
 *
 * The events of a Domain are those of the event model of an incremental
 * search: EdgeCostRaised and EdgeCostLowered, the change of the cost of an
 * edge \f$ ( u , v ) \f$ from \f$ \mathit{from} \f$ to \f$ \mathit{to} \f$
 * (an absent edge costing \f$ \infty \f$), whose type says the direction,
 * so that a search compiles the repair of each direction apart (a decrease
 * in \f$ O( 1 ) \f$, an increase only on the edge of the parent [see
 * figure 7 of Koenig, Likhachev and Furcy, AIJ 2004]); StateBlocked and
 * StateFreed, told together with the changes of the edges into and out of
 * the state, which are those that a search repairs; GoalAdded and
 * GoalRemoved; and TargetMoved, the state of the robot moved from
 * \f$ a \f$ to \f$ b \f$, i.e., the target of the search backward of
 * D* Lite, which adds \f$ h( a , b ) \f$ to \f$ k_m \f$ [see DStarLite].
 * Each one has the static effects and role of the events of ADS [see
 * ADS/Modification.h]; a Domain declares them as the list
 * DomainModifications [see Modifications.h for its subject and the
 * coalescing of a batch].
 *
 * The class of an event for a search, search_effects_v< E >, is a set of
 * the bits of SearchEffect: bounds_kept (the lower bounds that a search
 * holds stay valid, e.g., the \f$ g \f$ of an incremental search after a
 * rise of a cost, in the minimization), bounds_may_drop (they may not),
 * incumbent_dropped (the solution kept may become worse or infeasible),
 * data_only (only the data stored by the search change) and forget (what
 * was learned is to be forgotten). An event may declare it as its member
 * search_effects; otherwise it follows from its effects: a value that may
 * decrease drops the lower bounds, one that may increase drops the
 * incumbent, and an event with no effect changes only data.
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

#ifndef __PBeFS_ModelEvents
 #define __PBeFS_ModelEvents
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>

#include <cstddef>

#include <cstdint>

#include <optional>

#include "ADS/Modification.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*-------------------------- THE CLASS OF AN EVENT -------------------------*/
/*--------------------------------------------------------------------------*/
/// the sense of the optimization

enum class Sense {
 minimize ,     ///< the least value is sought
 maximize       ///< the largest value is sought
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// what an event does to a search, as bits [see search_effects_v]

struct SearchEffect {
 static constexpr unsigned bounds_kept = 1u;        ///< lower bounds valid
 static constexpr unsigned bounds_may_drop = 2u;    ///< ... maybe not
 static constexpr unsigned incumbent_dropped = 4u;  ///< the solution may go
 static constexpr unsigned data_only = 8u;          ///< only data change
 static constexpr unsigned forget = 16u;            ///< forget what was
 };                                                 ///< learned

/// \cond
namespace detail {

 /// the class for a search in the sense s of an event whose effects of ADS
 /// are x: data only with none; the bounds kept when the region does not
 /// grow and the objective does not move in the direction that improves
 /// (down in a minimization, up in a maximization), and the incumbent
 /// dropped when the region may shrink or the objective move in the
 /// direction that worsens

 [[nodiscard]] constexpr unsigned search_class( unsigned x , Sense s )
  noexcept {
  using ADS::mod::effect;
  if( ( x & ( effect::grows | effect::shrinks | effect::up |
              effect::down ) ) == 0 )
   return( SearchEffect::data_only | SearchEffect::bounds_kept );
  const unsigned better = s == Sense::minimize ? effect::down : effect::up;
  const unsigned worse = s == Sense::minimize ? effect::up : effect::down;
  return( ( x & ( effect::grows | better ) ? SearchEffect::bounds_may_drop
                                           : SearchEffect::bounds_kept ) |
          ( x & ( effect::shrinks | worse ) ? SearchEffect::incumbent_dropped
                                            : 0u ) );
  }

 /// the class of a rebuilding, which may change anything
 inline constexpr unsigned rebuilt_class = SearchEffect::forget |
  SearchEffect::bounds_may_drop | SearchEffect::incumbent_dropped;

 /// the class of the type E for a search in the sense S
 template< class E , Sense S >
 [[nodiscard]] consteval unsigned search_class_of( void ) noexcept {
  if constexpr( requires { E::search_effects; } )
   return( unsigned( E::search_effects ) );
  else
   if constexpr( ADS::mod::role_of< E > == ADS::mod::Role::Rebuild )
    return( rebuilt_class );
   else
    return( search_class( ADS::mod::effects_of< E > , S ) );
  }

}  // end( namespace detail )
/// \endcond

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the class of the event E for a search in the sense S: its member
/// search_effects, or that of its effects of ADS [see the file header]

template< class E , Sense S = Sense::minimize >
inline constexpr unsigned search_effects_v =
 detail::search_class_of< E , S >();

/// the class of the event e for a search in the sense s: that of its type,
/// or, for an event with a direction (e.direction(), as the changes of a
/// value of ADS), that of its effects with the direction in place of up
/// and down

template< class E >
[[nodiscard]] constexpr unsigned search_effects_of( const E & e ,
                                                    Sense s =
                                                     Sense::minimize ) {
 if constexpr( requires { E::search_effects; } )
  return( unsigned( E::search_effects ) );
 else
  if constexpr( ADS::mod::role_of< E > == ADS::mod::Role::Rebuild )
   return( detail::rebuilt_class );
  else
   if constexpr( requires { e.direction(); } ) {
    using ADS::mod::effect;
    return( detail::search_class( ( ADS::mod::effects_of< E > &
                                    ~( effect::up | effect::down ) ) |
                                  unsigned( e.direction() ) , s ) );
    }
   else
    return( detail::search_class( ADS::mod::effects_of< E > , s ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- THE EVENTS OF A DOMAIN -----------------------*/
/*--------------------------------------------------------------------------*/
/// the cost of the edge ( u , v ) changed from from to to
/** An absent edge costs \f$ \infty \f$ [see infinite_cost()], so that an
 * edge that appears is a change from \f$ \infty \f$ and one that
 * disappears a change to \f$ \infty \f$, and a state blocked or freed is
 * the change of each edge into it and out of it [see Ramalingam and Reps,
 * TR 1087, 1992, footnote 1]. The old cost is in the event because the
 * Domain no longer knows it, and because the repair of an incremental
 * search treats a decrease in \f$ O( 1 ) \f$ and an increase only when the
 * edge was the one of the parent [see figure 7 of Koenig, Likhachev and
 * Furcy, AIJ 2004]. */

template< class State , class Cost >
struct EdgeCostChanged {
 State u;                                         ///< the tail
 State v;                                         ///< the head
 Cost from;                                       ///< the cost before
 Cost to;                                         ///< the cost after
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the state t became a goal (added) or stopped being one

template< class State >
struct GoalChanged {
 State t;                                         ///< the state
 bool added;                                      ///< whether now a goal
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the cost of the edge ( u , v ) rose from from to to: the rise of ADS of
/// the cost of the arc h = ( u , v ) [see EdgeCostChanged, ADS::mod::Arc]

template< class State , class Cost >
using EdgeCostRaised = ADS::mod::Raised< ADS::mod::Cost ,
                                         ADS::mod::Arc< State > , Cost >;

/// the cost of the edge ( u , v ) fell from from to to [see EdgeCostRaised]

template< class State , class Cost >
using EdgeCostLowered = ADS::mod::Lowered< ADS::mod::Cost ,
                                           ADS::mod::Arc< State > , Cost >;

/// the EdgeCostChanged of a rise or of a fall e

template< class State , class Cost , unsigned Dir >
EdgeCostChanged< State , Cost > edge_change(
 const ADS::mod::Changed< ADS::mod::Cost , ADS::mod::Arc< State > , Cost ,
                          Dir > & e ) {
 return( EdgeCostChanged< State , Cost >{ e.h.u , e.h.v , e.from , e.to } );
 }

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
/// the events of an observable Domain of states State and costs Cost, the
/// last (ADS::mod::Rebuilt) saying that anything may have changed

template< class State , class Cost >
using DomainModifications = ADS::mod::list<
 EdgeCostRaised< State , Cost > , EdgeCostLowered< State , Cost > ,
 StateBlocked< State > , StateFreed< State > , GoalAdded< State > ,
 GoalRemoved< State > , TargetMoved< State > , ADS::mod::Rebuilt >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the change of the edge ( u , v ) from from to to, typed by its
/// direction, given to tell( e ) if it changes something

template< class State , class Cost , class F >
void tell_edge( const State & u , const State & v , Cost from , Cost to ,
                F && tell )
{
 if( to > from )
  tell( EdgeCostRaised< State , Cost >{ { u , v } , from , to } );
 else
  if( to < from )
   tell( EdgeCostLowered< State , Cost >{ { u , v } , from , to } );
 }

/*--------------------------------------------------------------------------*/
/*------------------- THE CONSOLIDATION WITHIN COMMUTING RUNS --------------*/
/*--------------------------------------------------------------------------*/
namespace detail {

 /// the kinds of the list L that an event of the kind X does not commute
 /// with by Commutes, as bits
 template< template< class , class > typename Commutes , class X ,
           class... E >
 constexpr std::uint64_t clashes_of( ADS::mod::list< E... > ) noexcept {
  std::uint64_t m = 0;
  std::size_t j = 0;
  ( ( m |= Commutes< X , E >::value ? 0 : ( std::uint64_t( 1 ) << j ) ,
      ++j ) , ... );
  return( m );
  }

 }  // end( namespace detail )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the key of an event of the list L for ADS::mod::Pending that
/// consolidates the events of one key only within a maximal run of events
/// that commute
/** The key is the number of the run and the key KeyOf()( x ) of the event;
 * a new run starts at an event of a kind X that does not commute with
 * some kind Y of the run, i.e., Commutes< X , Y >::value is false, two
 * events of the same key being composed rather than commuted. Called once
 * for each event, in their order, as Pending does, it keeps the order in
 * which the runs were told: the events of a key are merged within a run,
 * where those of different keys commute and any order of them is the
 * same, and never across an event that does not commute with them, which
 * the SMS++ rule of a FIFO queue of the modifications asks. The cost is a
 * test of a mask per event. Commutes is the commutation trait of the
 * events of L [see domain_commutes for those of a Domain]. */

template< class L , class Key , class KeyOf , class KeyHash ,
          template< class , class > typename Commutes >
class CommutingRuns {

 public:

 /// the key of an event within its run
 struct RunKey {
  std::size_t run;                                ///< the run
  Key key;                                        ///< the key in it
  bool operator==( const RunKey & ) const = default;
  };

 /// the hash of a RunKey
 struct Hash {
  std::uint64_t operator()( const RunKey & k ) const {
   return( std::uint64_t( KeyHash()( k.key ) ) ^
           ( std::uint64_t( k.run ) * 0xc2b2ae3d27d4eb4fULL ) );
   }
  };

 /// the key of x, which starts a new run if it does not commute with an
 /// event of the run

 std::optional< RunKey > operator()( const ADS::mod::variant_t< L > & x ) {
  if( f_kinds & c_clash[ x.index() ] ) {
   ++f_run;
   f_kinds = 0;
   }
  f_kinds |= std::uint64_t( 1 ) << x.index();
  return( RunKey{ f_run , KeyOf()( x ) } );
  }

 private:

 template< class... E >
 static constexpr auto clash_table( ADS::mod::list< E... > ) noexcept {
  return( std::array< std::uint64_t , sizeof...( E ) >{
           detail::clashes_of< Commutes , E >( L{} )... } );
  }

 /// the kinds that each kind does not commute with
 static constexpr auto c_clash = clash_table( L{} );

 std::size_t f_run = 0;                         ///< the current run
 std::uint64_t f_kinds = 0;                     ///< the kinds in it

 };  // end( class( CommutingRuns ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_ModelEvents */

/*--------------------------------------------------------------------------*/
/*------------------------- End File ModelEvents.h -------------------------*/
/*--------------------------------------------------------------------------*/
