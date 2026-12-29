/*--------------------------------------------------------------------------*/
/*------------------------- File BBModifications.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the typed modifications of a Branch-and-Bound (B&B)
 * problem whose data change between two searches: the events by which a
 * caller tells IncrementalBranchAndBound [see IncrementalBranchAndBound.h]
 * what changed, the rule by which each of them acts on the leaves of the
 * tree kept from the previous search, and their coalescing within a batch.
 *
 * The events say what happened to the subsets \f$ X( n ) \f$ of the nodes
 * and to the objective \f$ v \f$, the new ones being \f$ X'( n ) \f$ and
 * \f$ v' \f$, and each of them but the last three carries a test
 * affects( n ), true if the subset of the node \f$ n \f$ may be concerned
 * (an empty test is true on every node), which is the only way in which the
 * B&B learns which subtrees a change touches, since it knows nothing of
 * the nodes:
 *
 * - BBRegionRestricted: \f$ X'( n ) \subseteq X( n ) \f$ for every node,
 *   with equality where affects( n ) is false, and \f$ v' = v \f$;
 * - BBRegionEnlarged: \f$ X'( n ) \supseteq X( n ) \f$ for every node, with
 *   equality where affects( n ) is false, and \f$ v' = v \f$; bound( n , b ),
 *   if given, may return a bound of \f$ X'( n ) \f$ from the bound
 *   \f$ b \f$ that the tree holds for \f$ n \f$, which the caller knows how
 *   its evaluator computed (e.g., a bound of a relaxation raised by what the
 *   larger region can add to it);
 * - BBObjectiveChanged: \f$ X' = X \f$, and \f$ v' = v \f$ on
 *   \f$ X( n ) \f$ where affects( n ) is false; correction( n ), if given,
 *   may return a value \f$ \delta \f$ with
 *   \f$ v'( x ) \ge v( x ) + \delta \f$ (\f$ \le \f$ for a maximization)
 *   for every \f$ x \in X( n ) \f$, e.g., from a bound on the change of
 *   each coefficient over the node, and shift, if given, is such a
 *   \f$ \delta \f$ valid on every node concerned, used instead of
 *   correction;
 * - BBBoundsInvalidated: \f$ X'( n ) = X( n ) \f$ and \f$ v' = v \f$ on
 *   \f$ X( n ) \f$ where affects( n ) is false; what was learned of the
 *   affected subtrees (their bounds, their infeasibility, their feasible
 *   values, and the incumbent if it was found in one of them) is to be
 *   forgotten, e.g., because the caller changed its relaxation or does not
 *   know what changed there;
 * - BBIncumbentInvalidated: the incumbent is no longer feasible;
 * - BBIncumbentRevalued: the incumbent is still feasible, of the value
 *   given (after a change of the objective, say);
 * - BBNodesUpdated: the data that the nodes store changed, and update( n )
 *   brings the node \f$ n \f$ up to date (e.g., a sum over the decisions
 *   of the node that the objective changed); it is applied to every node
 *   the tree keeps.
 *
 * A leaf \f$ l \f$ of the kept tree has a bound \f$ \beta( l ) \f$, a kind
 * and possibly a feasible value \f$ \nu( l ) \f$ [see BBLeaf]. The rule of
 * an event on an affected leaf is the following, in the minimization (the
 * bounds being negated for a maximization), \f$ -\infty \f$ being the
 * unknown bound; a leaf that is not affected keeps all it has.
 *
 * \code{.unparsed}
 *  event                bound β(l)            infeasible     value ν(l)
 *  RegionRestricted     kept                  stays closed   dropped
 *  RegionEnlarged       bound(l, β), or −∞    reopened       kept
 *  ObjectiveChanged     β(l) + δ(l), or −∞    stays closed   dropped
 *  BoundsInvalidated    −∞                    reopened       dropped
 * \endcode
 *
 * The incumbent is dropped by an IncumbentInvalidated and a Rebuilt, by a
 * RegionRestricted, an ObjectiveChanged or a BoundsInvalidated that affects
 * the node at which it was found, and by none of the others, an
 * IncumbentRevalued setting it again. The rules are those of Proposition
 * 13.24 of the manual applied to each leaf rather than to the whole tree,
 * and section 13.12 proves them.
 *
 * Each event has the static effects and role of the events of ADS [see
 * ADS/Modification.h] and its class for a search [see search_effects_v in
 * core/ModelEvents.h], which is that of the table above:
 *
 * \code{.unparsed}
 *  event                effects        role      class for a search
 *  RegionRestricted     shrinks        Erase     bounds kept, incumbent
 *  RegionEnlarged       grows          Insert    bounds may drop
 *  ObjectiveChanged     its direction  Change    by the direction and the
 *                                                sense [see below]
 *  BoundsInvalidated    all            Replace   bounds may drop,
 *                                                incumbent, forget
 *  IncumbentInvalidated up             Erase     bounds kept, incumbent
 *  IncumbentRevalued    up, down       Change    bounds kept
 *  NodesUpdated         none           Other     bounds kept, data only
 *  ADS::mod::Rebuilt    all            Rebuild   forget
 * \endcode
 *
 * The class of an ObjectiveChanged follows from its direction (up, down or
 * both when unknown) and from the sense of the problem [see
 * search_effects_of()]: a rise keeps the bounds of a minimization and may
 * drop its incumbent, a fall keeps those of a maximization; with both, it
 * may drop the bounds and the incumbent. A Rebuilt says that anything may
 * have changed: the events before it are dropped, and the search after it
 * is from the root [see IncrementalBranchAndBound].
 *
 * so that a problem tells them through a subject of ADS to the
 * incremental search attached to it [see IncrementalBranchAndBound], and
 * a batch keeps the bounds and the infeasible leaves when none of its
 * events may drop the bounds [see BBBatch::restricting()].
 *
 * Within a batch the events act on each leaf in the order in which they
 * were told, so that the batch acts as their composition, which the
 * repair computes in one pass over the leaves; before that, BBBatch drops
 * the events that a later one makes useless: a BoundsInvalidated of every
 * node drops the RegionRestricted, RegionEnlarged, ObjectiveChanged and
 * BoundsInvalidated told before it, and two ObjectiveChanged of every
 * node with a constant shift (or neither a shift nor a correction) told
 * one after the other become one by the coalescing by key of ADS, valid
 * for their composition since the \f$ \delta \f$ of two changes add up:
 * its shift is the sum of theirs when both have one, and otherwise it has
 * no bound on the change, as the one of the two that has none; one with a
 * correction of each node and no shift is kept as it is. The incumbent, a
 * single item, is updated as each event is told; for this reason a batch
 * of ADS hands the events of a problem over as they were told, and
 * BBBatch coalesces them.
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

#ifndef __PBeFS_BBModifications
 #define __PBeFS_BBModifications
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>

#include <cstddef>

#include <functional>

#include <optional>

#include <span>

#include <type_traits>

#include <utility>

#include <variant>

#include <vector>

#include "PBeFS/bnb/BranchAndBound.h"

#include "PBeFS/core/ModelEvents.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- EVENTS ---------------------------------*/
/*--------------------------------------------------------------------------*/
/// a test on the nodes: true if the subset of the node may be concerned by
/// a change; an empty test is true on every node

template< class Node >
using BBNodeTest = std::function< bool( const Node & ) >;

/// a value that a caller may know of a node, e.g., a bound or a correction

template< class Node , class V >
using BBNodeValue = std::function< std::optional< V >( const Node & ) >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the subsets of the nodes shrank, those where affects is false staying
/// the same; the objective did not change

template< class Node , class V = double >
struct BBRegionRestricted {
 static constexpr unsigned effects = ADS::mod::effect::shrinks;
 static constexpr ADS::mod::Role role = ADS::mod::Role::Erase;
 static constexpr unsigned search_effects = SearchEffect::bounds_kept |
                                           SearchEffect::incumbent_dropped;
 BBNodeTest< Node > affects;                    ///< the nodes concerned
 };

/// the subsets of the nodes grew, those where affects is false staying the
/// same; the objective did not change
/** The children that the previous searches generated must still cover the
 * subsets of their parents [see (A1) in BranchAndBound.h], which the caller
 * has to ensure (e.g., by generating also the children that are infeasible
 * when they are generated). bound( n , b ), if given, returns a bound (in
 * the sense of the problem) of the new subset of n, b being the bound that
 * the tree holds for n (always a finite one, possibly that of an ancestor,
 * e.g., for a child pruned before its evaluation), or nothing if it knows
 * none. affects and bound are called at the next search, after the later
 * changes of the batch: they must read only values captured when the
 * event is built, not the data of the problem at the search. */

template< class Node , class V = double >
struct BBRegionEnlarged {
 static constexpr unsigned effects = ADS::mod::effect::grows;
 static constexpr ADS::mod::Role role = ADS::mod::Role::Insert;
 static constexpr unsigned search_effects = SearchEffect::bounds_may_drop;
 BBNodeTest< Node > affects;                    ///< the nodes concerned
 /// a bound of the new subset from the one held, if known
 std::function< std::optional< V >( const Node & , V ) > bound;
 };

/// the objective changed on the subsets where affects is true; the subsets
/// did not change
/** correction( n ), if given, returns a value \f$ \delta \f$ with
 * \f$ v'( x ) \ge v( x ) + \delta \f$ for every element \f$ x \f$ of the
 * subset of n (\f$ v'( x ) \le v( x ) + \delta \f$ for a maximization), or
 * nothing if it knows none; shift, if given, is a constant such
 * \f$ \delta \f$ of every node concerned, used instead of correction, which
 * two events of every node merge by a sum with no allocation (an event of
 * every node with neither makes the merge have neither). dir is the
 * direction of the change of the values, ADS::mod::effect::up if none
 * falls, down if none rises, both (the default) if unknown, which
 * direction() gives to the summary of the effects of a batch, so that the
 * class of the event for a search follows from it and from the sense [see
 * search_effects_of()]: a rise keeps the bounds of a minimization, a fall
 * those of a maximization. affects and correction are called at the next
 * search, after the later changes of the batch: they must read only
 * values captured when the event is built, not the data of the problem at
 * the search, or the corrections of two events would see both changes. */

template< class Node , class V = double >
struct BBObjectiveChanged {
 static constexpr unsigned effects = ADS::mod::effect::up |
                                    ADS::mod::effect::down;
 static constexpr ADS::mod::Role role = ADS::mod::Role::Change;
 BBNodeTest< Node > affects;                    ///< the nodes concerned
 BBNodeValue< Node , V > correction;            ///< the bound on the change
 unsigned dir = effects;                        ///< the direction
 std::optional< V > shift = std::nullopt;       ///< one for every node

 /// the direction of the change [see dir]
 [[nodiscard]] constexpr unsigned direction( void ) const noexcept {
  return( dir );
  }
 };

/// what was learned of the subtrees where affects is true is forgotten, the
/// incumbent included if its node is among them (a BBIncumbentRevalued
/// after it keeps the incumbent when the change left it feasible)

template< class Node , class V = double >
struct BBBoundsInvalidated {
 static constexpr unsigned effects = ADS::mod::effect::all;
 static constexpr ADS::mod::Role role = ADS::mod::Role::Replace;
 static constexpr unsigned search_effects = SearchEffect::bounds_may_drop |
                                           SearchEffect::incumbent_dropped |
                                           SearchEffect::forget;
 BBNodeTest< Node > affects;                    ///< the nodes concerned
 };

/// the incumbent is no longer feasible

struct BBIncumbentInvalidated {
 static constexpr unsigned effects = ADS::mod::effect::up;
 static constexpr ADS::mod::Role role = ADS::mod::Role::Erase;
 static constexpr unsigned search_effects = SearchEffect::bounds_kept |
                                           SearchEffect::incumbent_dropped;
 };

/// the incumbent is still feasible, of the given value (in the sense of the
/// problem)

template< class V = double >
struct BBIncumbentRevalued {
 static constexpr unsigned effects = ADS::mod::effect::up |
                                    ADS::mod::effect::down;
 static constexpr ADS::mod::Role role = ADS::mod::Role::Change;
 static constexpr unsigned search_effects = SearchEffect::bounds_kept;
 V value;                                       ///< its new value
 };

/// the data stored in the nodes changed; update( n ) brings n up to date

template< class Node >
struct BBNodesUpdated {
 static constexpr unsigned effects = 0u;
 static constexpr ADS::mod::Role role = ADS::mod::Role::Other;
 static constexpr unsigned search_effects = SearchEffect::bounds_kept |
                                           SearchEffect::data_only;
 std::function< void( Node & ) > update;        ///< the update of a node
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the modifications of a B&B problem with nodes Node and values V

template< class Node , class V = double >
using BBModifications = ADS::mod::list< BBRegionRestricted< Node , V > ,
                                        BBRegionEnlarged< Node , V > ,
                                        BBObjectiveChanged< Node , V > ,
                                        BBBoundsInvalidated< Node , V > ,
                                        BBIncumbentInvalidated ,
                                        BBIncumbentRevalued< V > ,
                                        BBNodesUpdated< Node > ,
                                        ADS::mod::Rebuilt >;

/// one of the BBModifications, the variant of ADS of their list

template< class Node , class V = double >
using BBModification = ADS::mod::variant_t< BBModifications< Node , V > >;

/*--------------------------------------------------------------------------*/
/*---------------------------- THE COALESCING ------------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// whether a later BoundsInvalidated of every node makes the event x
 /// useless [see the file header]: a restriction, an enlargement, a change
 /// of the objective or an invalidation of the bounds

 template< class Node , class V >
 bool bb_erasable( const BBModification< Node , V > & x ) {
  return( std::holds_alternative< BBRegionRestricted< Node , V > >( x ) ||
          std::holds_alternative< BBRegionEnlarged< Node , V > >( x ) ||
          std::holds_alternative< BBObjectiveChanged< Node , V > >( x ) ||
          std::holds_alternative< BBBoundsInvalidated< Node , V > >( x ) ||
          std::holds_alternative< ADS::mod::Rebuilt >( x ) );
  }

 /// the key of an event of a batch for ADS::mod::Pending: the number of
 /// its run for an ObjectiveChanged of every node with a shift or with no
 /// correction, so that each run of consecutive ones is merged into one,
 /// and none for the others, which are kept as they are and end the run;
 /// called once for each event, in their order

 template< class Node , class V >
 struct bb_run_key {
  std::size_t run = 0;                          ///< the current run

  std::optional< std::size_t > operator()(
   const BBModification< Node , V > & x ) {
   if( const auto * o = std::get_if< BBObjectiveChanged< Node , V > >( & x )
       ; o && ! o->affects && ( o->shift || ! o->correction ) )
    return( run );
   ++run;
   return( std::nullopt );
   }
  };

 /// the merge of two ObjectiveChanged of every node of the same run, y
 /// before x, for ADS::mod::Pending, valid for their composition: since
 /// \f$ v' \ge v + \delta_y \f$ and \f$ v'' \ge v' + \delta_x \f$ give
 /// \f$ v'' \ge v + \delta_y + \delta_x \f$ (\f$ \le \f$ for a
 /// maximization), the shift is the sum of theirs when both have one, and
 /// otherwise the correction of a node is the sum of the \f$ \delta \f$
 /// that each of them gives to it (its shift, or else its correction),
 /// none if either gives none; an event with neither gives none

 template< class Node , class V >
 struct bb_merge_objective {
  std::optional< BBModification< Node , V > > operator()(
   const BBModification< Node , V > & y ,
   const BBModification< Node , V > & x ) const {
   using Obj = BBObjectiveChanged< Node , V >;
   const Obj & a = std::get< Obj >( y );
   const Obj & b = std::get< Obj >( x );
   Obj m{ nullptr , nullptr , a.dir | b.dir };
   if( a.shift && b.shift )
    m.shift = V( *a.shift + *b.shift );
   else
    if( ( a.shift || a.correction ) && ( b.shift || b.correction ) )
     m.correction = [ sa = a.shift , ca = a.correction ,
                      sb = b.shift , cb = b.correction ]( const Node & n )
      -> std::optional< V > {
      const std::optional< V > da = sa ? sa : ca( n );
      if( ! da )
       return( std::nullopt );
      const std::optional< V > db = sb ? sb : cb( n );
      if( ! db )
       return( std::nullopt );
      return( V( *da + *db ) );
      };
   return( BBModification< Node , V >( std::move( m ) ) );
   }
  };

 /// tells each event of ev to the holder of a subject s [see
 /// ADS::mod::SubjectMember], which discards them at compile time when
 /// nobody may want them

 template< class S , class M >
 void bb_tell( S & s , const std::vector< M > & ev ) {
  for( const auto & e : ev )
   std::visit( [ & ]( const auto & x ) { s.tell( x ); } , e );
  }

 /// the classes of an event of the B&B P for the summary of a batch: its
 /// class for a search in the sense of P [see search_effects_of()], and the
 /// bit objective if it is an ObjectiveChanged

 template< BranchAndBound P >
 struct bb_classes {
  static constexpr unsigned objective = 32u;   ///< an ObjectiveChanged

  template< class E >
  unsigned operator()( const E & x ) const {
   return( search_effects_of( x , P::sense ) |
           ( std::is_same_v< E , BBObjectiveChanged< typename P::node_type ,
                                                     bb_value_t< P > > > ?
             objective : 0u ) );
   }
  };

}  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS BBBatch ------------------------------*/
/*--------------------------------------------------------------------------*/
/// the modifications told since the last search, and the incumbent that
/// they leave
/** told( e ) adds the event e to a holder ADS::mod::Pending, which merges
 * it as it arrives with the previous one when both are ObjectiveChanged of
 * every node, and drops, when e is a BoundsInvalidated of every node, the
 * events that it makes useless [see the file header], and updates the
 * incumbent (value in the
 * minimization, \f$ +\infty \f$ if dropped, and the node at which it was
 * found) by the rules of the file header. apply( l ) applies the events,
 * in their order, to the leaf l (bound and value in the minimization),
 * and returns what they did to it [see Effect]; it only reads the batch
 * and the tests and callables of its events, and it may run on several
 * leaves at the same time, which those must then allow, once events() has
 * been called after the last told() (the first call after a told()
 * coalesces the events, and is not safe in parallel), and update( l )
 * applies only the NodesUpdated. restricting(), in \f$ O( 1 ) \f$ from
 * the union of the classes of the events told [see search_effects_v], is
 * true if the batch has only RegionRestricted, ObjectiveChanged that keep
 * the bounds by their direction (a rise in a minimization, a fall in a
 * maximization), incumbent events and NodesUpdated, the case of
 * Proposition 13.24 (ii) in which the bounds and
 * the infeasible leaves of the tree all stay valid. */

template< BranchAndBound P >
class BBBatch {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using Node = typename P::node_type;            ///< the node type
 using Value = bb_value_t< P >;                 ///< the value type
 using Modification = BBModification< Node , Value >;  ///< an event
 using Leaf = BBLeaf< Node , Value >;           ///< a leaf

 /// what the events of a batch did to a leaf
 struct Effect {
  bool corrected = false;           ///< its bound moved by a correction
  bool lost = false;                ///< its bound became unknown
  bool reopened = false;            ///< it was infeasible, and is no more
  bool dropped = false;             ///< its feasible value was dropped
  };

/*-------------------------------- TELLING ---------------------------------*/
 /// adds the event e

 void told( Modification e ) {
  using Tr = BBValueTraits< Value >;
  std::visit( [ & ]( auto & x ) {
   using E = std::decay_t< decltype( x ) >;
   if constexpr( std::is_same_v< E , BBIncumbentInvalidated > ||
                 std::is_same_v< E , ADS::mod::Rebuilt > )
    f_z = Tr::infinity();
   else
    if constexpr( std::is_same_v< E , BBIncumbentRevalued< Value > > ) {
     if( f_node )
      f_z = detail::bb_signed< P >( x.value );
     }
    else
     if constexpr( std::is_same_v< E , BBNodesUpdated< Node > > ) {
      if( f_node && x.update )
       x.update( *f_node );
      }
     else
      if constexpr( std::is_same_v< E , BBRegionRestricted< Node ,
                                                            Value > > ||
                    std::is_same_v< E , BBObjectiveChanged< Node ,
                                                            Value > > ||
                    std::is_same_v< E , BBBoundsInvalidated< Node ,
                                                             Value > > ) {
       if( Tr::finite( f_z ) && ( ( ! f_node ) || ( ! x.affects ) ||
                                  x.affects( *f_node ) ) )
        f_z = Tr::infinity();
       }
   }, e );
  push( std::move( e ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the incumbent: its value z (in the minimization, infinity() if
 /// none) and the node at which it was found, if any

 void set_incumbent( Value z , std::optional< Node > n ) {
  f_z = z;
  f_node = std::move( n );
  }

/*-------------------------------- READING ---------------------------------*/
 /// the incumbent value left by the events (in the minimization)

 [[nodiscard]] Value incumbent( void ) const noexcept { return( f_z ); }

 /// the node of the incumbent, if any

 [[nodiscard]] const std::optional< Node > & incumbent_node( void ) const
  noexcept { return( f_node ); }

 /// the events of the batch, after the coalescing

 [[nodiscard]] const std::vector< Modification > & events( void ) const {
  if( f_dirty ) {
   for( const auto & x : f_pend.take() )
    v_ev.push_back( x );
   f_dirty = false;
   }
  return( v_ev );
  }

 /// the events told, before the coalescing

 [[nodiscard]] std::size_t told_count( void ) const noexcept {
  return( f_sum.events );
  }

 /// true if no event of the batch may drop the bounds: restrictions of the
 /// region, changes of the objective in the direction that worsens it,
 /// events of the incumbent and updates of the nodes

 [[nodiscard]] bool restricting( void ) const {
  constexpr unsigned lose = SearchEffect::bounds_may_drop |
                            SearchEffect::forget;
  return( ( f_sum.classes & lose ) == 0 );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the union of the effects of ADS of the events told [see
 /// ADS::mod::effects_of], 0 if none

 [[nodiscard]] unsigned effects( void ) const noexcept {
  return( f_sum.effects );
  }

 /// true if the batch has an ObjectiveChanged, which changes the values of
 /// the leaves even when it keeps their bounds

 [[nodiscard]] bool changes_objective( void ) const noexcept {
  return( ( f_sum.classes & Classes::objective ) != 0 );
  }

 /// the events told with each effect of ADS: grows, shrinks, up and down

 [[nodiscard]] const std::array< std::size_t , 4 > & by_effect( void ) const
  noexcept { return( f_sum.byEffect ); }

/*-------------------------------- APPLYING --------------------------------*/
 /// applies the events to the leaf l (in the minimization)

 Effect apply( Leaf & l ) const {
  Effect f;
  for( const auto & e : events() )
   std::visit( LeafApplier{ l , f } , e );
  return( f );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// applies the NodesUpdated of the batch, in their order, to the leaf l

 void update( Leaf & l ) const {
  for( const auto & e : events() )
   if( const auto * x = std::get_if< BBNodesUpdated< Node > >( & e ) ;
       x && x->update )
    x->update( l.node );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// forgets the events, keeping the incumbent

 void clear( void ) noexcept {
  static_cast< void >( f_pend.take() );
  v_ev.clear();
  f_dirty = false;
  f_sum.reset();
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 // drops the feasible value of l
 static void drop( Leaf & l , Effect & f ) {
  if( BBValueTraits< Value >::finite( l.value ) ) {
   l.value = BBValueTraits< Value >::none();
   f.dropped = true;
   }
  }

 // what an event does to a leaf (in the minimization) [see apply()]: one
 // operator() per event, rather than a generic lambda with a branch per
 // event, so that each one is compiled once per problem
 struct LeafApplier {
  Leaf & l;                         // the leaf
  Effect & f;                       // what the events did to it

  using Tr = BBValueTraits< Value >;

  void operator()( const BBNodesUpdated< Node > & x ) const {
   if( x.update )
    x.update( l.node );
   }

  void operator()( const BBIncumbentInvalidated & ) const {}

  void operator()( const BBIncumbentRevalued< Value > & ) const {}

  void operator()( const ADS::mod::Rebuilt & ) const {
   drop( l , f );                   // everything forgotten
   reopen();
   lose();
   }

  void operator()( const BBRegionRestricted< Node , Value > & x ) const {
   if( concerns( x ) )
    drop( l , f );
   }

  void operator()( const BBRegionEnlarged< Node , Value > & x ) const {
   if( ! concerns( x ) )
    return;
   const bool infeasible = l.kind == BBLeafKind::infeasible;
   std::optional< Value > b;
   if( x.bound && ( ! infeasible ) && Tr::finite( l.bound ) )
    b = x.bound( l.node , detail::bb_signed< P >( l.bound ) );
   reopen();
   if( b )
    l.bound = detail::bb_signed< P >( Value( *b ) );
   else
    lose();
   }

  void operator()( const BBObjectiveChanged< Node , Value > & x ) const {
   if( ! concerns( x ) )
    return;
   drop( l , f );
   if( ( l.kind == BBLeafKind::infeasible ) ||
       ( l.bound == - Tr::infinity() ) )
    return;
   std::optional< Value > c;
   if( x.shift )
    c = x.shift;
   else if( x.correction )
    c = x.correction( l.node );
   if( c && Tr::finite( l.bound ) ) {
    l.bound = l.bound + detail::bb_signed< P >( Value( *c ) );
    f.corrected = true;
    }
   else
    lose();
   }

  void operator()( const BBBoundsInvalidated< Node , Value > & x ) const {
   if( ! concerns( x ) )
    return;
   drop( l , f );
   reopen();
   lose();
   }

  // true if the event x concerns the leaf
  template< class E >
  bool concerns( const E & x ) const {
   return( ( ! x.affects ) || x.affects( l.node ) );
   }

  // an infeasible leaf is open again
  void reopen( void ) const {
   if( l.kind == BBLeafKind::infeasible ) {
    l.kind = BBLeafKind::open;
    f.reopened = true;
    }
   }

  // the bound of the leaf is unknown
  void lose( void ) const {
   l.bound = - Tr::infinity();
   f.lost = true;
   }
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 // adds e to the batch
 void push( Modification && e ) {
  std::visit( [ & ]( const auto & x ) { f_sum.add( x ); } , e );
  if( ! v_ev.empty() ) {             // read since: merged again with e
   for( const auto & x : v_ev )
    f_pend.push( x );
   v_ev.clear();
   }
  const auto * inv = std::get_if< BBBoundsInvalidated< Node , Value > >( & e );
  if( ( inv && ! inv->affects ) ||    // the events before it made useless
      std::holds_alternative< ADS::mod::Rebuilt >( e ) ) {
   const auto net = f_pend.take();
   std::vector< Modification > kept;
   for( const auto & x : net )
    if( ! detail::bb_erasable< Node , Value >( x ) )
     kept.push_back( x );
   for( const auto & x : kept )
    f_pend.push( x );
   }
  f_pend.push( e );
  f_dirty = true;
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 mutable ADS::mod::Pending< BBModifications< Node , Value > ,
                           detail::bb_run_key< Node , Value > ,
                           detail::bb_merge_objective< Node , Value > >
  f_pend;                                       ///< the events consolidated
 mutable std::vector< Modification > v_ev;      ///< ... taken from f_pend
 mutable bool f_dirty = false;                  ///< v_ev to compute again
 using Classes = detail::bb_classes< P >;      // the classes of an event
 ADS::mod::ClassSummary< Classes > f_sum;       ///< the summary of the
                                                ///< events told
 Value f_z = BBValueTraits< Value >::infinity();  ///< the incumbent value
 std::optional< Node > f_node;                  ///< ... and its node

 };  // end( class( BBBatch ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*----------------------- THE COALESCING OF A BATCH ------------------------*/
/*--------------------------------------------------------------------------*/

/// \cond

namespace ADS::mod
{

/// the net effect of a batch of ADS of the events of a B&B problem [see
/// BBModifications.h]: the events as told, since the incumbent follows each
/// of them (a change of the objective that a later invalidation of the
/// bounds makes useless still drops it), and BBBatch coalesces them as
/// they arrive

template< class Node , class V >
struct coalesce_traits< PBeFS_di_unipi_it::BBModifications< Node , V > > {

 using Var = PBeFS_di_unipi_it::BBModification< Node , V >;  ///< an event

 /// the events B
 static std::vector< Var > coalesce( std::span< const Var > B ) {
  return( std::vector< Var >( B.begin() , B.end() ) );
  }

 };  // end( struct( coalesce_traits ) )

}  // end( namespace ADS::mod )

/// \endcond

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_BBModifications */

/*--------------------------------------------------------------------------*/
/*---------------------- End File BBModifications.h ------------------------*/
/*--------------------------------------------------------------------------*/
