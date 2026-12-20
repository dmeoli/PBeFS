/*--------------------------------------------------------------------------*/
/*-------------------------- File TreePolicies.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the policies of BestFirstEngine [see Engine.h] that
 * search the tree of a B&B problem, i.e., a tree whose nodes are reached by
 * one path and need no closed list: the configuration TreeConfig of a
 * search, the queue of the open nodes with the node of the dive TreeOpen
 * (the Selection of the options, plunging and the selection by locality),
 * the lazy evaluation TreeEval (a selected node is pruned or evaluated and
 * branched, by detail::bb_process()), the children TreeChildren (pushed,
 * the best one diving with plunging), the rule TreeRule (the pruning of
 * the options, by the tolerance or by the mode), the incumbent
 * TreeIncumbent, the leaves TreeKeep (the frontier and the bounds of the
 * leaves), the limits TreeLimits (the nodes evaluated and the time, before
 * the selection), the nodes handed over while running TreeFeed [see
 * BBFeed], the incumbent and the bound shared by other searches TreeShared
 * and the periodic report of the bound TreeReport. BranchAndBoundSearch is
 * the engine with these policies; the parallel searches of a B&B problem
 * will reuse them with their own pools.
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

// first, since BranchAndBound.h includes this file where its
// BranchAndBoundSearch needs the policies
#include "PBeFS/bnb/BranchAndBound.h"

#ifndef __PBeFS_TreePolicies
 #define __PBeFS_TreePolicies
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <chrono>

#include <cstddef>

#include <cstdint>

#include <optional>

#include <utility>

#include <vector>

#include "PBeFS/core/Engine.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*---------------------------- STRUCT TreeConfig ---------------------------*/
/*--------------------------------------------------------------------------*/
/// what the policies of a tree search are built from: the problem, the
/// options, the observer, the index of the worker, the feed (nullptr for
/// none), the clock of the search, which the time limit reads, and the stop
/// flag of the caller (nullptr for none)

template< BranchAndBound P , class Observer >
struct TreeConfig {
 const P & problem;                                   ///< the problem
 const BasicBBOptions< bb_value_t< P > > & options;   ///< the options
 Observer & obs;                                      ///< the observer
 unsigned worker = 0;                                 ///< the worker
 BBFeed< typename P::node_type , bb_value_t< P > > * feed = nullptr;
                                                      ///< the feed
 const Stopwatch & clock;                             ///< the clock
 const std::atomic< bool > * stop = nullptr;          ///< the stop flag
 };

/*--------------------------------------------------------------------------*/
/*---------------------------- STRUCT TreeTypes ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the types of a tree search on P: the evaluator of a worker, the cursor
/// on the children of a node and, with lazy_children, the parent and the
/// open node [see detail::BBLazyItem]

template< BranchAndBound P >
struct TreeTypes {
 using Node = typename P::node_type;            ///< the node type
 using Value = bb_value_t< P >;                 ///< the value type
 using W = decltype( detail::bb_worker( std::declval< const P & >() ,
                                        0u ) );  ///< the evaluator
 using Cursor = decltype( detail::bb_children< P >(
                 std::declval< W & >() ,
                 std::declval< const Node & >() ) );  ///< the cursor
 using Parent = detail::BBLazyParent< Node , Value , Cursor >;  ///< ...
 using Lazy = detail::BBLazyItem< Node , Value , Cursor >;  ///< an open node
 };

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS TreeOpen -----------------------------*/
/*--------------------------------------------------------------------------*/
/// the open nodes of a tree search: the BBQueue, ordered by the Selection
/// of the options, and the node of the dive, which plunging extracts before
/// the queue; with the selection by locality the node extracted is the one
/// nearest to the last evaluated among those close to the best bound, and
/// with the trails each node knows its position in the tree [see BBTrail];
/// with lazy_children [see detail::bb_lazy()] the open nodes are in a queue
/// of their own, each with its parent, whose children after it are not
/// built yet [see detail::BBLazyItem]

template< BranchAndBound P , class Observer >
class TreeOpen {

 public:

 using Node = typename P::node_type;            ///< the node type
 using Value = bb_value_t< P >;                 ///< the value type
 using Item = typename BBQueue< Node , Value >::Item;  ///< an open node
 using Lazy = typename TreeTypes< P >::Lazy;    ///< a lazy open node
 using LItem = typename BBQueue< Lazy , Value >::Item;  ///< ... in its queue

 /// a selected node with its trail
 struct Handle {
  Item it;                       ///< the node, its bound and its depth
  BBTrailPtr t;                  ///< its trail, if tracked
  std::optional< LItem > lz;     ///< the node, with lazy_children
  };

 template< class C >
 explicit TreeOpen( const C & c )
  : f_p( c.problem ) , f_o( c.options ) , f_obs( c.obs ) ,
    f_id( c.worker ) , f_sel( c.options.selection ) ,
    f_track( c.options.locality.select || c.options.locality.count ) ,
    f_local( c.options.locality.select &&
             ( ( f_sel == Selection::best_first ) ||
               ( f_sel == Selection::plunging ) ) ) ,
    f_lazy( detail::bb_lazy< P , typename TreeTypes< P >::W >( c.options ) &&
            ! f_local ) ,
    f_q( f_sel , c.options.ties_by_depth ) ,
    f_lq( f_sel , c.options.ties_by_depth ) {}

 /// pushes the open node it with the trail t
 template< class E > void push( E & e , Item && it , BBTrailPtr t ) {
  const Value key = detail::bb_key( f_p , it.node , it.bound , it.depth ,
                                     f_sel );
  f_q.push( std::move( it.node ) , it.bound , it.depth , key ,
            std::move( t ) );
  f_obs.on_open_push( f_id , f_q.size() );
  e.st.max_open = std::max( e.st.max_open , f_q.size() );
  }

 /// pushes the lazy open node x, standing with the bound b, at the depth
 /// d, with the trail t and, if not 0, the place seq among the ties
 template< class E >
 void lpush( E & e , Lazy && x , Value b , unsigned d , BBTrailPtr t ,
             std::uint64_t seq = 0 ) {
  const Value key = detail::bb_key( f_p , x.node , x.bound , d , f_sel );
  f_lq.push( std::move( x ) , b , d , key , std::move( t ) , seq );
  f_obs.on_open_push( f_id , f_lq.size() );
  e.st.max_open = std::max( e.st.max_open , f_lq.size() );
  }

 /// pushes a node that starts the search, at the depth d with the bound b
 template< class E > void start( E & e , Node && n , Value b , unsigned d ) {
  BBTrailPtr t = f_track ? bb_trail( nullptr , d ) : nullptr;
  if( f_lazy )
   lpush( e , Lazy{ std::move( n ) , b , nullptr } , b , d , std::move( t ) );
  else
   push( e , Item{ std::move( n ) , b , d } , std::move( t ) );
  }

 /// with lazy_children, pushes the child c of bound cb of the parent pa,
 /// with pa if it is kept, in the place that PROCESS gives it among the
 /// ties [see detail::bb_lazy_process()]
 template< class E , class Ptr >
 void push_next( E & e , Ptr & pa , Node && c , Value cb ) {
  const unsigned d = pa->depth + 1;
  const Value b = detail::bb_lazy_cover( *pa , cb , f_o.prune_level );
  BBTrailPtr t = f_track ? bb_trail( pa->trail , d ,
                                     detail::bb_edge_cost( f_p , c ) )
                         : nullptr;
  const std::uint64_t seq = detail::bb_lazy_seq( *pa );
  auto kept = detail::bb_lazy_kept( pa );
  lpush( e , Lazy{ std::move( c ) , cb , std::move( kept ) } , b , d ,
         std::move( t ) , seq );
  }

 /// with lazy_children, the places in the order of the pushes of the
 /// children of a node branched
 [[nodiscard]] std::uint64_t reserve( void ) {
  return( f_lq.reserve( detail::bb_lazy_places ) );
  }

 /// pushes the leaf l, which starts the search [see BestFirstEngine::run()]
 template< class E >
 void seed( E & e , BBLeaf< Node , Value > && l ) {
  start( e , std::move( l.node ) , l.bound , l.depth );
  }

 /// the node it of the dive, with the trail t
 void dive( Item && it , BBTrailPtr t ) {
  f_dive.emplace( std::move( it ) );
  f_dive_t = std::move( t );
  }

 /// whether the trails are tracked
 [[nodiscard]] bool tracked( void ) const noexcept { return( f_track ); }

 /// the nodes of a tree are never stale
 template< class E > static void drop_stale( E & ) noexcept {}

 [[nodiscard]] bool empty( void ) const noexcept {
  return( f_q.empty() && f_lq.empty() && ! f_dive );
  }

 /// the least bound of the queues and of the dive
 template< class E > [[nodiscard]] Value best_key( E & ) const {
  return( std::min( { f_q.best_bound() , f_lq.best_bound() ,
                      f_dive ? f_dive->bound : BBValueTraits< Value >::
                                                infinity() } ) );
  }

 /// the open nodes, and that of the dive, become pruned leaves
 template< class E > void drain( E & e ) {
  e.st.pruned_extracted += e.keep.fr.add( f_q , BBLeafKind::pruned );
  e.st.pruned_extracted += ldrop( e , BBLeafKind::pruned );
  if( f_dive ) {
   ++e.st.pruned_extracted;
   e.keep.fr.add( std::move( f_dive->node ) , f_dive->bound ,
                  f_dive->depth , BBLeafKind::pruned );
   f_dive.reset();
   }
  }

 /// the node of the dive, if any, otherwise the first of the queue or, by
 /// locality, the nearest to the last evaluated
 template< class E > [[nodiscard]] Handle select( E & e ) {
  Handle h;
  if( f_lazy ) {   // the next child, then the next of its parent
   h.lz.emplace( f_lq.pop( & h.t ) );
   f_obs.on_open_pop( f_id , f_lq.size() );
   return( h );
   }
  if( f_dive ) {
   h.t = std::move( f_dive_t );
   h.it = std::move( *f_dive );
   }
  else
   if( ! f_local ) {
    h.it = f_q.pop( & h.t );
    f_obs.on_open_pop( f_id , f_q.size() );
    }
   else {
    const Value base = f_q.best_bound();
    const Value cut = e.inc.cut();
    h.it = f_q.pop_near( [ & ]( const Value & b ) {
                          return( detail::bb_near( b , base , cut ,
                                                   f_o.locality ) );
                          } , f_o.locality.scan , f_last.get() , & h.t ,
                          & e.st.scanned );
    f_obs.on_open_pop( f_id , f_q.size() );
    }
  f_dive.reset();
  return( h );
  }

 [[nodiscard]] static bool stale( const Handle & ) noexcept {
  return( false );
  }

 template< class E > static void after_expansion( E & ,
                                                  const Handle & ) noexcept {}

 /// the distance of the trail t from that of the last node evaluated, and t
 /// as the last one [see BBStats::moved]
 void moved( BBStats & st , const BBTrailPtr & t ) {
  st.moved += bb_distance( f_last.get() , t.get() );
  f_last = t;
  }

 /// the open nodes, and that of the dive, as leaves of the given kind,
 /// when the search ends
 template< class E > void leave( E & e , BBLeafKind kind ) {
  e.keep.fr.add( f_q , kind );
  ( void ) ldrop( e , kind );
  if( f_dive )
   e.keep.fr.add( std::move( f_dive->node ) , f_dive->bound , f_dive->depth ,
                  kind );
  }

 /// the queue
 [[nodiscard]] const BBQueue< Node , Value > & queue( void ) const noexcept {
  return( f_q );
  }

 private:

 /// the lazy open nodes as leaves of the given kind, the children left in
 /// the cursors of their parents included [see detail::bb_lazy_drop()];
 /// the number of the nodes dropped
 template< class E > std::uint64_t ldrop( E & e , BBLeafKind kind ) {
  return( detail::bb_lazy_drop< P >( f_lq , kind ,
                                     [ & ] { return( e.inc.cut() ); } ,
                                     [ & ]( Value v , const Node & n ) {
                                      return( e.inc.improve( v , n ) );
                                      } , f_o , e.st , e.keep.fr , f_obs ,
                                     f_id ) );
  }

 const P & f_p;                                ///< the problem
 const BasicBBOptions< Value > & f_o;          ///< the options
 Observer & f_obs;                             ///< the observer
 unsigned f_id;                                ///< the worker
 Selection f_sel;                              ///< the selection
 bool f_track;                                 ///< the trails are kept
 bool f_local;                                 ///< selection by locality
 bool f_lazy;                                  ///< lazy_children
 BBQueue< Node , Value > f_q;                  ///< the queue
 BBQueue< Lazy , Value > f_lq;                 ///< that of lazy_children
 std::optional< Item > f_dive;                 ///< the node of the dive
 BBTrailPtr f_dive_t;                          ///< ... its trail
 BBTrailPtr f_last;                            ///< that of the last one

 };  // end( class( TreeOpen ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS TreeEval -----------------------------*/
/*--------------------------------------------------------------------------*/
/// the lazy evaluation of a tree search: a selected node, its bound raised
/// to the shared one, is pruned by its bound or evaluated, and then pruned,
/// a leaf (whose value may improve the incumbent) or branched, its children
/// collected by TreeChildren [see detail::bb_process()]; with
/// BasicBBOptions::dominance and a DominatingBranchAndBound, a node strictly
/// dominated by a child pushed before is discarded when selected and a
/// child dominated by one when generated [see BBDominance], and with
/// lazy_children a selected node pushes only its first child that survives
/// and then the next child of its parent [see detail::bb_lazy_process()]

template< BranchAndBound P , class Observer >
class TreeEval {

 public:

 using Node = typename P::node_type;            ///< the node type
 using Value = bb_value_t< P >;                 ///< the value type
 using Item = typename BBQueue< Node , Value >::Item;  ///< an open node

 template< class C >
 explicit TreeEval( const C & c )
  : f_o( c.options ) , f_obs( c.obs ) , f_id( c.worker ) ,
    f_w( detail::bb_worker( c.problem , c.worker ) ) {
  if constexpr( DominatingBranchAndBound< P > )
   if( c.options.dominance && ( c.options.mode != BBMode::enumerate ) )
    f_dom.emplace( c.problem );
  }

 template< class E , class Handle >
 [[nodiscard]] Verdict on_select( E & e , Handle & h ) {
  const auto cut = [ & ] { return( e.inc.cut() ); };
  const auto improve = [ & ]( Value v , const Node & n ) {
   return( e.inc.improve( v , n ) );
   };
  const std::uint64_t before = e.st.evaluated;
  if( h.lz ) {     // lazy_children: no children to push afterwards
   auto & it = *h.lz;
   detail::bb_lazy_process< P >( it.node.node ,
                                 std::max( it.node.bound ,
                                           e.shared.bound() ) ,
                                 it.depth , h.t , std::move( it.node.parent ) ,
                                 f_w , cut , improve , [ & ] {
                                  return( e.open.reserve() );
                                  } , [ & ]( auto & pa , Node && c ,
                                             Value cb ) {
                                  e.open.push_next( e , pa , std::move( c ) ,
                                                    cb );
                                  } , f_o , e.st , e.keep.fr , f_obs , f_id );
   if( e.open.tracked() && ( e.st.evaluated != before ) )
    e.open.moved( e.st , h.t );
   return( Verdict::pruned );
   }
  h.it.bound = std::max( h.it.bound , e.shared.bound() );
  if constexpr( DominatingBranchAndBound< P > )
   if( f_dom && f_dom->strictly_dominated( h.it.node ) ) {
    discard( e , std::move( h.it.node ) , h.it.bound , h.it.depth );
    return( Verdict::pruned );
    }
  e.children.kids.clear();
  detail::bb_process< P >( h.it.node , h.it.bound , h.it.depth , f_w , cut ,
                           improve ,
                           [ & ]( Node && c , Value b , unsigned d ) {
                            if constexpr( DominatingBranchAndBound< P > )
                             if( f_dom && ! f_dom->admit( c ) ) {
                              discard( e , std::move( c ) , b , d );
                              return;
                              }
                            e.children.kids.push_back(
                             Item{ std::move( c ) , b , d } );
                            } , f_o , e.st , e.keep.fr , f_obs , f_id );
  if( e.open.tracked() && ( e.st.evaluated != before ) )
   e.open.moved( e.st , h.t );
  return( e.children.kids.empty() ? Verdict::pruned : Verdict::expand );
  }

 private:

 /// the node n of bound b and depth d discarded by the dominance: a pruned
 /// leaf that does not lower the bound, not reported to the observer
 template< class E >
 static void discard( E & e , Node && n , Value b , unsigned d ) {
  ++e.st.dominated;
  if( e.keep.fr.kept( BBLeafKind::pruned ) )
   e.keep.fr.add( std::move( n ) , b , d , BBLeafKind::pruned , false );
  }

 const BasicBBOptions< Value > & f_o;          ///< the options
 Observer & f_obs;                             ///< the observer
 unsigned f_id;                                ///< the worker
 typename TreeTypes< P >::W f_w;               ///< the evaluator
 /// the states of the dominance, if P gives one and the options ask
 std::optional< typename detail::bb_dominance< P >::type > f_dom;

 };  // end( class( TreeEval ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS TreeChildren ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the children of a node of a tree search, pushed in the queue; with
/// plunging, the best one (the last of least bound, i.e., the first given by
/// the problem, since detail::bb_process() passes them in reverse) dives
/// instead if its bound is within plunge_gap of the best bound

template< BranchAndBound P >
class TreeChildren {

 public:

 using Node = typename P::node_type;            ///< the node type
 using Value = bb_value_t< P >;                 ///< the value type
 using Item = typename BBQueue< Node , Value >::Item;  ///< an open node

 template< class C >
 explicit TreeChildren( const C & c )
  : f_p( c.problem ) , f_o( c.options ) {}

 template< class E , class Handle >
 void expand( E & e , Handle & h ) {
  using Tr = BBValueTraits< Value >;
  std::size_t k = kids.size();
  if( f_o.selection == Selection::plunging ) {
   std::size_t c = 0;
   for( std::size_t j = 1 ; j < kids.size() ; ++j )
    if( kids[ j ].bound <= kids[ c ].bound )
     c = j;
   const Value cut = e.inc.cut();
   const Value b0 = std::min( e.open.queue().best_bound() ,
                              kids[ c ].bound );
   if( ! Tr::finite( cut ) ||
       Tr::within( kids[ c ].bound , b0 , cut , f_o.plunge_gap ) )
    k = c;
   }
  const bool track = e.open.tracked();
  for( std::size_t j = 0 ; j < kids.size() ; ++j ) {
   BBTrailPtr kt = track ? bb_trail( h.t , kids[ j ].depth ,
                                     detail::bb_edge_cost( f_p ,
                                                         kids[ j ].node ) )
                         : nullptr;
   if( j == k )
    e.open.dive( std::move( kids[ j ] ) , std::move( kt ) );
   else
    e.open.push( e , std::move( kids[ j ] ) , std::move( kt ) );
   }
  }

 std::vector< Item > kids;       ///< the children of the node evaluated

 private:

 const P & f_p;                                ///< the problem
 const BasicBBOptions< Value > & f_o;          ///< the options

 };  // end( class( TreeChildren ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS TreeRule -----------------------------*/
/*--------------------------------------------------------------------------*/
/// the rule of a tree search: a bound is live if the options do not prune
/// it against the incumbent [see detail::bb_prunable()], which depends on
/// the mode, the tolerances and the target

template< BranchAndBound P >
class TreeRule {

 public:

 using Value = bb_value_t< P >;                 ///< the value type

 template< class C >
 explicit TreeRule( const C & c ) : f_o( c.options ) {}

 [[nodiscard]] bool live( const Value & b , const Value & cut ) const {
  return( ! detail::bb_prunable< P >( b , cut , f_o ) );
  }

 /// a B&B ends when no open node can improve, not at a selected node
 [[nodiscard]] static constexpr bool stop_at_selected( void ) noexcept {
  return( false );
  }

 private:

 const BasicBBOptions< Value > & f_o;          ///< the options

 };  // end( class( TreeRule ) )

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS TreeIncumbent ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the incumbent of a tree search: its value (in the minimization) and its
/// node, the cut being the incumbent or the shared incumbent if less; the
/// cut is always known, \f$ +\infty \f$ when there is none, since the
/// options may prune without an incumbent [see detail::bb_prunable()]

template< BranchAndBound P >
class TreeIncumbent {

 public:

 using Node = typename P::node_type;            ///< the node type
 using Value = bb_value_t< P >;                 ///< the value type

 template< class C >
 explicit TreeIncumbent( const C & c )
  : f_o( c.options ) ,
    value( c.options.incumbent ? detail::bb_signed< P >( *c.options.incumbent )
                               : BBValueTraits< Value >::infinity() ) ,
    f_cut( value ) {}

 [[nodiscard]] static constexpr bool known( void ) noexcept { return( true ); }

 [[nodiscard]] const Value & cut( void ) const noexcept { return( f_cut ); }

 /// the cut lowered to the shared incumbent v
 void share( const Value & v ) noexcept { f_cut = std::min( f_cut , v ); }

 /// no incumbent, as when the change of a problem has made it infeasible
 /// [see BBIncumbentInvalidated]
 void reset( void ) {
  value = f_cut = BBValueTraits< Value >::infinity();
  node.reset();
  }

 /// the value v (in the minimization) of the incumbent, as when the change
 /// of a problem has changed it [see BBIncumbentRevalued]
 void revalue( const Value & v ) noexcept { value = f_cut = v; }

 /// the leaf n of value v, which becomes the incumbent if below the cut
 bool improve( Value v , const Node & n ) {
  if( v >= f_cut )
   return( false );
  value = f_cut = v;
  node = n;
  if( f_o.on_incumbent )
   f_o.on_incumbent( detail::bb_signed< P >( v ) );
  return( true );
  }

 private:

 const BasicBBOptions< Value > & f_o;          ///< the options

 public:

 Value value;                    ///< the incumbent
 std::optional< Node > node;     ///< its node

 private:

 Value f_cut;                    ///< what prunes

 };  // end( class( TreeIncumbent ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- STRUCT TreeKeep ----------------------------*/
/*--------------------------------------------------------------------------*/
/// what a tree search keeps of the explored part: the leaves, with the least
/// bound of those that bound the optimum [see detail::BBFrontier]

template< BranchAndBound P >
struct TreeKeep {

 using Leaf = BBLeaf< typename P::node_type , bb_value_t< P > >;  ///< a leaf

 template< class C > explicit TreeKeep( const C & c ) : fr( c.options ) {}

 /// the leaves kept, with their bounds in the minimization
 [[nodiscard]] const std::vector< Leaf > & leaves( void ) const noexcept {
  return( fr.leaves );
  }

 /// moves the leaves kept, with their bounds and values in the sense of P,
 /// into v, so that a later search starts from them [see
 /// BestFirstEngine::run( seeds )]
 void take( std::vector< Leaf > & v ) { fr.template take< P >( v ); }

 detail::BBFrontier< typename P::node_type , bb_value_t< P > > fr;
                                               ///< the leaves

 };  // end( struct( TreeKeep ) )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS TreeLimits ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the limits of a tree search, tested before the selection: the nodes
/// evaluated, the time [see BasicBBOptions::node_limit and time_limit] and
/// the stop flag of the caller, which ends the search with Outcome::aborted
/// [see BranchAndBoundSearch::set_stop()], the time also while waiting for
/// the feed

template< BranchAndBound P >
class TreeLimits {

 public:

 template< class C >
 explicit TreeLimits( const C & c ) noexcept
  : f_nodes( c.options.node_limit ) , f_time( c.options.time_limit ) ,
    f_clock( c.clock ) , f_stop( c.stop ) {}

 template< class E >
 [[nodiscard]] std::optional< Outcome > waiting( E & ) const {
  if( ( f_time > 0 ) && ( f_clock.seconds() >= f_time ) )
   return( Outcome::time_limit );
  return( std::nullopt );
  }

 template< class E >
 [[nodiscard]] std::optional< Outcome > before( E & e ) const {
  if( f_nodes && ( e.st.evaluated >= f_nodes ) )
   return( Outcome::node_limit );
  if( const auto w = waiting( e ) )
   return( w );
  if( f_stop && f_stop->load( std::memory_order_relaxed ) )
   return( Outcome::aborted );
  return( std::nullopt );
  }

 template< class E >
 [[nodiscard]] static std::optional< Outcome > after( E & ) noexcept {
  return( std::nullopt );
  }

 private:

 std::uint64_t f_nodes;          ///< the limit on the nodes, 0 for none
 double f_time;                  ///< that on the seconds, 0 for none
 const Stopwatch & f_clock;      ///< the clock of the search
 const std::atomic< bool > * f_stop;  ///< the stop flag, if any

 };  // end( class( TreeLimits ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS TreeFeed -----------------------------*/
/*--------------------------------------------------------------------------*/
/// the nodes handed over to a tree search while it runs [see BBFeed]: they
/// start the search as they come, and until the feed is closed the search
/// waits for them when the queue is empty, their bound (if told) bounding
/// the best one

template< BranchAndBound P >
class TreeFeed {

 public:

 using Value = bb_value_t< P >;                 ///< the value type
 using Feed = BBFeed< typename P::node_type , Value >;  ///< the feed type

 template< class C >
 explicit TreeFeed( const C & c ) noexcept
  : f_feed( c.feed ) , f_open( c.feed != nullptr ) {}

 template< class E > void absorb( E & e ) {
  if( ! ( f_open && f_feed->ready() ) )
   return;
  const auto r = f_feed->take( [ & ]( auto && x ) {
   e.open.start( e , std::move( x.node ) ,
                 detail::bb_signed< P >( x.bound ) , x.depth );
   } );
  f_open = ! r.first;
  f_pend = r.second ? detail::bb_signed< P >( *r.second )
                    : - BBValueTraits< Value >::infinity();
  }

 /// whether the feed may give more nodes
 [[nodiscard]] bool more( void ) const noexcept { return( f_open ); }

 void wait( void ) const { f_feed->wait( std::chrono::milliseconds( 1 ) ); }

 /// the bound b lowered to that of the nodes to come, if any may
 [[nodiscard]] Value bound( Value b ) const noexcept {
  return( f_open ? std::min( b , f_pend ) : b );
  }

 /// the nodes still in the feed, if any, as leaves of the given kind of
 /// the search e when it ends, and the bound of those that may come
 template< class E > void leave( E & e , BBLeafKind kind ) {
  if( ! f_feed )
   return;
  auto & fr = e.keep.fr;
  const auto r = f_feed->take( [ & ]( auto && x ) {
   fr.add( std::move( x.node ) , detail::bb_signed< P >( x.bound ) ,
           x.depth , kind );
   } );
  if( ! r.first )
   fr.note( r.second ? detail::bb_signed< P >( *r.second )
                     : - BBValueTraits< Value >::infinity() , kind );
  }

 /// the feed, nullptr if none
 [[nodiscard]] Feed * feed( void ) const noexcept { return( f_feed ); }

 private:

 Feed * f_feed;                  ///< the feed, if any
 bool f_open;                    ///< the feed may give more nodes
 Value f_pend = - BBValueTraits< Value >::infinity();
                                 ///< a bound on those to come

 };  // end( class( TreeFeed ) )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS TreeShared ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the values that a tree search shares with other searches [see
/// BasicBBOptions::shared_incumbent and shared_bound]: the shared incumbent
/// lowers the cut, and the shared bound, which never decreases, raises the
/// best bound and the bound of each selected node

template< BranchAndBound P >
class TreeShared {

 public:

 using Value = bb_value_t< P >;                 ///< the value type

 static constexpr bool active = true;   ///< the best bound is read

 template< class C >
 explicit TreeShared( const C & c ) noexcept : f_o( c.options ) {}

 template< class E > void read( E & e ) {
  if( f_o.shared_incumbent )
   e.inc.share( detail::bb_signed< P >( f_o.shared_incumbent() ) );
  if( f_o.shared_bound )
   f_sb = std::max( f_sb , detail::bb_shared_bound< P >( f_o ) );
  }

 /// the best bound b of the open nodes, lowered to that of the nodes the
 /// feed may give and raised to the shared one
 template< class E >
 [[nodiscard]] Value best( E & e , Value b ) const {
  return( std::max( e.feed.bound( b ) , f_sb ) );
  }

 /// the shared bound
 [[nodiscard]] const Value & bound( void ) const noexcept { return( f_sb ); }

 private:

 const BasicBBOptions< Value > & f_o;          ///< the options
 Value f_sb = - BBValueTraits< Value >::infinity();  ///< the shared bound

 };  // end( class( TreeShared ) )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS TreeReport ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the periodic report of the bound of a tree search [see
/// BasicBBOptions::on_bound and bound_period]: every bound_period nodes
/// evaluated, the least of the best bound, of the leaves and of the
/// incumbent, passed only when it rises

template< BranchAndBound P >
class TreeReport {

 public:

 using Value = bb_value_t< P >;                 ///< the value type

 static constexpr bool active = true;   ///< the best bound is read

 template< class C >
 explicit TreeReport( const C & c ) noexcept
  : f_o( c.options ) ,
    f_period( std::max( c.options.bound_period , std::size_t( 1 ) ) ) {}

 template< class E > void offer( E & e , const Value & b ) {
  if( ! ( f_o.on_bound && ( e.st.evaluated >= f_read ) ) )
   return;
  f_read = e.st.evaluated + f_period;
  f_rep.template offer< P >( std::min( { b , e.keep.fr.low ,
                                         e.inc.value } ) , f_o.on_bound );
  }

 /// the last report, of the bound b of the search
 void last( const Value & b ) {
  f_rep.template offer< P >( b , f_o.on_bound );
  }

 private:

 const BasicBBOptions< Value > & f_o;          ///< the options
 std::size_t f_period;                         ///< the period
 std::uint64_t f_read = 0;                     ///< the next reading
 detail::BBBoundReport< Value > f_rep;         ///< the bounds passed

 };  // end( class( TreeReport ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- STRUCT TreePolicies --------------------------*/
/*--------------------------------------------------------------------------*/
/// the policies of a sequential tree search over the B&B problem P, with the
/// observer Observer [see BestFirstEngine]

template< BranchAndBound P , class Observer >
struct TreePolicies {
 using Open = TreeOpen< P , Observer >;
 using Closed = NoClosed;
 using Eval = TreeEval< P , Observer >;
 using Children = TreeChildren< P >;
 using Rule = TreeRule< P >;
 using Inc = TreeIncumbent< P >;
 using Keep = TreeKeep< P >;
 using Limits = TreeLimits< P >;
 using Feed = TreeFeed< P >;
 using Shared = TreeShared< P >;
 using Report = TreeReport< P >;
 using Stats = BBStats;
 };

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_TreePolicies */

/*--------------------------------------------------------------------------*/
/*------------------------- End File TreePolicies.h ------------------------*/
/*--------------------------------------------------------------------------*/
