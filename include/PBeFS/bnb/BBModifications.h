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
 *   each coefficient over the node;
 * - BBBoundsInvalidated: what was learned of the affected subtrees (their
 *   bounds, their infeasibility, their feasible values) is to be forgotten,
 *   e.g., because the caller changed its relaxation or does not know what
 *   changed there;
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
 * The incumbent is dropped by an IncumbentInvalidated, by a
 * RegionRestricted or an ObjectiveChanged that affects the node at which it
 * was found, and by none of the others, an IncumbentRevalued setting it
 * again. The rules are those of Proposition 13.24 of the manual applied to
 * each leaf rather than to the whole tree, and section 13.12 proves them.
 *
 * Each event has the static effects and role of the events of ADS [see
 * ADS/Modification.h] and its class for a search [see search_effects_v in
 * core/ModelEvents.h], which is that of the table above:
 *
 * \code{.unparsed}
 *  event                effects        role      class for a search
 *  RegionRestricted     shrinks        Erase     bounds kept, incumbent
 *  RegionEnlarged       grows          Insert    bounds may drop
 *  ObjectiveChanged     up, down       Change    bounds may drop, incumbent
 *  BoundsInvalidated    all            Replace   bounds may drop, forget
 *  IncumbentInvalidated up             Erase     bounds kept, incumbent
 *  IncumbentRevalued    up, down       Change    bounds kept
 *  NodesUpdated         none           Other     bounds kept, data only
 * \endcode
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
 * node told one after the other become one, whose correction is the sum of
 * theirs, by the coalescing by key of ADS. The incumbent, a single item,
 * is updated as each event is told; for this reason a batch of ADS hands
 * the events of a problem over as they were told, and BBBatch coalesces
 * them.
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
 * the tree holds for n (always a finite one), or nothing if it knows
 * none. */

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
 * nothing if it knows none. */

template< class Node , class V = double >
struct BBObjectiveChanged {
 static constexpr unsigned effects = ADS::mod::effect::up |
                                    ADS::mod::effect::down;
 static constexpr ADS::mod::Role role = ADS::mod::Role::Change;
 static constexpr unsigned search_effects = SearchEffect::bounds_may_drop |
                                           SearchEffect::incumbent_dropped;
 BBNodeTest< Node > affects;                    ///< the nodes concerned
 BBNodeValue< Node , V > correction;            ///< the bound on the change
 };

/// what was learned of the subtrees where affects is true is forgotten

template< class Node , class V = double >
struct BBBoundsInvalidated {
 static constexpr unsigned effects = ADS::mod::effect::all;
 static constexpr ADS::mod::Role role = ADS::mod::Role::Replace;
 static constexpr unsigned search_effects = SearchEffect::bounds_may_drop |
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
                                        BBNodesUpdated< Node > >;

/// one of the BBModifications, the variant of ADS of their list

template< class Node , class V = double >
using BBModification = ADS::mod::variant_t< BBModifications< Node , V > >;

/*--------------------------------------------------------------------------*/
/*---------------------------- THE COALESCING ------------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// the events B told in a batch without those that a later one makes
 /// useless [see the file header]: the restrictions, enlargements,
 /// changes of the objective and invalidations of the bounds before the
 /// last BoundsInvalidated of every node, and each run of consecutive
 /// ObjectiveChanged of every node merged into one by coalesceByKey(),
 /// the key of each being the number of its run, whose correction is the
 /// sum of theirs

 template< class Node , class V >
 std::vector< BBModification< Node , V > > bb_coalesce(
  const std::vector< BBModification< Node , V > > & B ) {
  using M = BBModification< Node , V >;
  using Inv = BBBoundsInvalidated< Node , V >;
  using Obj = BBObjectiveChanged< Node , V >;
  const auto erased = []( const M & x ) {
   return( std::holds_alternative< BBRegionRestricted< Node , V > >( x ) ||
           std::holds_alternative< BBRegionEnlarged< Node , V > >( x ) ||
           std::holds_alternative< Obj >( x ) ||
           std::holds_alternative< Inv >( x ) );
   };
  std::size_t cut = 0;                  // the last Inv of every node
  for( std::size_t i = 0 ; i < B.size() ; ++i )
   if( const auto * x = std::get_if< Inv >( & B[ i ] ) ; x && ! x->affects )
    cut = i;
  std::vector< M > kept;
  kept.reserve( B.size() );
  for( std::size_t i = 0 ; i < B.size() ; ++i )
   if( ( i >= cut ) || ! erased( B[ i ] ) )
    kept.push_back( B[ i ] );
  std::size_t run = 0;
  const auto key = [ & run ]( const M & x ) -> std::optional< std::size_t > {
   if( const auto * o = std::get_if< Obj >( & x ) ; o && ! o->affects )
    return( run );
   ++run;
   return( std::nullopt );
   };
  const auto compose = []( const M & y , const M & x ) -> std::optional< M > {
   Obj a = std::get< Obj >( y );
   const Obj & b = std::get< Obj >( x );
   if( a.correction && b.correction )
    a.correction = [ c = std::move( a.correction ) ,
                     d = b.correction ]( const Node & n )
                     -> std::optional< V > {
     const std::optional< V > p = c( n );
     if( ! p )
      return( std::nullopt );
     const std::optional< V > q = d( n );
     if( ! q )
      return( std::nullopt );
     return( V( *p + *q ) );
     };
   else
    a.correction = nullptr;
   return( M( std::move( a ) ) );
   };
  return( ADS::mod::coalesceByKey< BBModifications< Node , V > >(
           std::span< const M >( kept ) , key , compose ) );
  }

 /// tells each event of ev to the holder of a subject s [see
 /// ADS::mod::SubjectMember], which discards them at compile time when
 /// nobody may want them

 template< class S , class M >
 void bb_tell( S & s , const std::vector< M > & ev ) {
  for( const auto & e : ev )
   std::visit( [ & ]( const auto & x ) { s.tell( x ); } , e );
  }

}  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS BBBatch ------------------------------*/
/*--------------------------------------------------------------------------*/
/// the modifications told since the last search, and the incumbent that
/// they leave
/** told( e ) adds the event e, dropping those that it makes useless and
 * merging it with the previous one when both are ObjectiveChanged of every
 * node [see the file header], and updates the incumbent (value in the
 * minimization, \f$ +\infty \f$ if dropped, and the node at which it was
 * found) by the rules of the file header. apply( l ) applies the events,
 * in their order, to the leaf l (bound and value in the minimization),
 * and returns what they did to it [see Effect]; it only reads the batch
 * and the tests and callables of its events, and it may run on several
 * leaves at the same time, which those must then allow, and update( l )
 * applies only the NodesUpdated. restricting() is
 * true if the batch has only RegionRestricted, incumbent events and
 * NodesUpdated, the case of Proposition 13.24 (ii) in which the bounds and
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
   if constexpr( std::is_same_v< E , BBIncumbentInvalidated > )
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
   v_ev = detail::bb_coalesce< Node , Value >( v_raw );
   f_dirty = false;
   }
  return( v_ev );
  }

 /// the events told, before the coalescing

 [[nodiscard]] std::size_t told_count( void ) const noexcept {
  return( f_told );
  }

 /// true if the batch has only restrictions of the region, events of the
 /// incumbent and updates of the nodes

 [[nodiscard]] bool restricting( void ) const {
  constexpr unsigned lose = SearchEffect::bounds_may_drop |
                            SearchEffect::forget;
  for( const auto & e : events() )
   if( std::visit( []< class E >( const E & ) {
        return( ( search_effects_v< E > & lose ) != 0 ); } , e ) )
    return( false );
  return( true );
  }

/*-------------------------------- APPLYING --------------------------------*/
 /// applies the events to the leaf l (in the minimization)

 Effect apply( Leaf & l ) const {
  using Tr = BBValueTraits< Value >;
  const Value inf = Tr::infinity();
  Effect f;
  for( const auto & e : events() )
   std::visit( [ & ]( const auto & x ) {
    using E = std::decay_t< decltype( x ) >;
    if constexpr( std::is_same_v< E , BBNodesUpdated< Node > > ) {
     if( x.update )
      x.update( l.node );
     }
    else
     if constexpr( std::is_same_v< E , BBIncumbentInvalidated > ||
                   std::is_same_v< E , BBIncumbentRevalued< Value > > )
      return;
     else {
      if( x.affects && ! x.affects( l.node ) )
       return;
      const bool infeasible = l.kind == BBLeafKind::infeasible;
      if constexpr( std::is_same_v< E , BBRegionRestricted< Node ,
                                                            Value > > )
       drop( l , f );
      else
       if constexpr( std::is_same_v< E , BBRegionEnlarged< Node ,
                                                           Value > > ) {
        std::optional< Value > b;
        if( x.bound && ( ! infeasible ) && Tr::finite( l.bound ) )
         b = x.bound( l.node , detail::bb_signed< P >( l.bound ) );
        if( infeasible ) {
         l.kind = BBLeafKind::open;
         f.reopened = true;
         }
        if( b )
         l.bound = detail::bb_signed< P >( Value( *b ) );
        else {
         l.bound = - inf;
         f.lost = true;
         }
        }
       else
        if constexpr( std::is_same_v< E , BBObjectiveChanged< Node ,
                                                              Value > > ) {
         drop( l , f );
         if( infeasible || ( l.bound == - inf ) )
          return;
         std::optional< Value > c;
         if( x.correction )
          c = x.correction( l.node );
         if( c && Tr::finite( l.bound ) ) {
          l.bound = l.bound + detail::bb_signed< P >( Value( *c ) );
          f.corrected = true;
          }
         else {
          l.bound = - inf;
          f.lost = true;
          }
         }
        else {                              // BoundsInvalidated
         drop( l , f );
         if( infeasible ) {
          l.kind = BBLeafKind::open;
          f.reopened = true;
          }
         l.bound = - inf;
         f.lost = true;
         }
      }
    } , e );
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
  v_raw.clear();
  v_ev.clear();
  f_dirty = false;
  f_told = 0;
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

 // adds e to the batch
 void push( Modification && e ) {
  ++f_told;
  v_raw.push_back( std::move( e ) );
  f_dirty = true;
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 std::vector< Modification > v_raw;             ///< the events told
 mutable std::vector< Modification > v_ev;      ///< ... coalesced
 mutable bool f_dirty = false;                  ///< v_ev to compute again
 std::size_t f_told = 0;                        ///< the events told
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
