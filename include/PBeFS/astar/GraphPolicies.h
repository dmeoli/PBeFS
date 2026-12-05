/*--------------------------------------------------------------------------*/
/*-------------------------- File GraphPolicies.h --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the policies of BestFirstEngine [see Engine.h] that
 * search an implicit graph, i.e., a Domain whose states may be reached by
 * several paths: the configuration GraphConfig of a search, the OPEN list
 * with stale entries GraphOpen, the closed list TableClosed (a NodePool and
 * a NodeTable), the eager evaluation GraphEval (a selected node is closed
 * and goal-tested), the two-phase expansion GraphChildren (the successors
 * generated with the slots of their lookups prefetched, then admitted, a
 * cheaper path reopening a node), the rule GraphRule (a Weight or the
 * UnitWeight of A*), the incumbent GraphIncumbent (the goal of least g
 * generated, and the goal selected) and the node limit on the stored nodes
 * GraphLimits. AStar is the engine with these policies; the parallel
 * searches of a Domain will reuse them with their own pools.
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

#ifndef __PBeFS_GraphPolicies
 #define __PBeFS_GraphPolicies
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <cstddef>

#include <cstdint>

#include <optional>

#include <type_traits>

#include <vector>

#include "PBeFS/astar/Domain.h"

#include "PBeFS/astar/Node.h"

#include "PBeFS/astar/NodeTable.h"

#include "PBeFS/astar/OpenList.h"

#include "PBeFS/astar/Solution.h"

#include "PBeFS/astar/Weight.h"

#include "PBeFS/core/Engine.h"

#include "PBeFS/core/SearchObserver.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*---------------------------- STRUCT GraphConfig --------------------------*/
/*--------------------------------------------------------------------------*/
/// what the policies of a graph search are built from: the Domain, the
/// options, the rule (a Weight or the UnitWeight), the observer and the
/// index of the worker

template< Domain D , class W , class Observer >
struct GraphConfig {
 const D & domain;                   ///< the Domain
 const SearchOptions & options;      ///< the options
 const W & rule;                     ///< the rule
 Observer & obs;                     ///< the observer
 unsigned worker = 0;                ///< the index of the worker
 };

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS GraphOpen ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the OPEN list Open of a graph search, whose entries are stale when their
/// node has been closed or improved since they were pushed [see OpenEntry]:
/// they are dropped when selected, and from the top before the test of the
/// incumbent; it records its largest size, for the bytes of the search

template< class Open , class Observer >
class GraphOpen {

 public:

 using NodeT = std::remove_pointer_t< decltype(
  std::declval< Open & >().top().node ) >;      ///< the node type
 using Handle = OpenEntry< NodeT >;            ///< a selected entry

 template< class C >
 explicit GraphOpen( const C & c ) : f_obs( c.obs ) , f_id( c.worker ) {}

 /// pushes the node n of g with the key k
 void push( NodeT * n , decltype( NodeT::g ) g , decltype( NodeT::g ) k ) {
  f_q.push( n , g , k );
  f_obs.on_open_push( f_id , f_q.size() );
  }

 /// the stale entries at the top dropped, once a goal is known
 template< class E > void drop_stale( E & e ) {
  if( ! e.inc.known() )
   return;
  while( ! f_q.empty() && f_q.top().stale() ) {
   ( void ) f_q.pop();
   f_obs.on_open_pop( f_id , f_q.size() );
   }
  }

 [[nodiscard]] bool empty( void ) const noexcept { return( f_q.empty() ); }

 template< class E > [[nodiscard]] auto best_key( E & ) {
  return( f_q.top_f() );
  }

 /// nothing is kept of the open nodes of a graph search
 template< class E > void drain( E & ) const noexcept {}

 template< class E > [[nodiscard]] Handle select( E & ) {
  const Handle h = f_q.pop();
  f_obs.on_open_pop( f_id , f_q.size() );
  return( h );
  }

 [[nodiscard]] static bool stale( const Handle & h ) noexcept {
  return( h.stale() );
  }

 /// the largest size, after the children of a node are pushed
 template< class E > void after_expansion( E & , const Handle & ) noexcept {
  f_peak = std::max( f_peak , f_q.size() );
  }

 /// the bytes of OPEN at its largest
 [[nodiscard]] std::size_t bytes( void ) const noexcept {
  return( f_peak * open_entry_bytes< Open >() );
  }

 private:

 Open f_q;                       ///< the OPEN list
 std::size_t f_peak = 1;         ///< its largest size
 Observer & f_obs;               ///< the observer
 unsigned f_id;                  ///< the worker

 };  // end( class( GraphOpen ) )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS TableClosed ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the closed list of a graph search: the nodes NodeT in a NodePool, found
/// by their states in a table with the places S [see ClosedSlots]

template< class NodeT , ClosedSlots S >
class TableClosed {

 public:

 using Table = closed_table_t< NodeT , S >;     ///< the table

 template< class C >
 explicit TableClosed( const C & c )
  : f_table( c.options.expected_nodes
             ? Table::slots_for( c.options.expected_nodes ) : 1024 ,
             f_pool ) {}

 /// the node of the state s of hash h, inserted by make() if new, and
 /// whether it is new
 template< class State , class Make >
 auto find_or_insert( const State & s , std::uint64_t h , Make && make ) {
  return( f_table.find_or_insert( s , h , [ & ] {
   NodeT * n = f_pool.allocate();
   *n = make();
   return( n );
   } ) );
  }

 /// the node of the state s of hash h, nullptr if none
 template< class State >
 [[nodiscard]] NodeT * find( const State & s , std::uint64_t h ) const {
  return( f_table.find( s , h ) );
  }

 void prefetch( std::uint64_t h ) const noexcept { f_table.prefetch( h ); }

 [[nodiscard]] std::size_t stored( void ) const noexcept {
  return( f_pool.size() );
  }

 [[nodiscard]] std::size_t bytes( void ) const noexcept {
  return( f_pool.bytes() + f_table.bytes() );
  }

 private:

 NodePool< NodeT > f_pool;       ///< the nodes
 Table f_table;                  ///< their places

 };  // end( class( TableClosed ) )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS GraphRule -----------------------------*/
/*--------------------------------------------------------------------------*/
/// the rule W of a graph search (a Weight, or the UnitWeight of A*): its
/// keys, live(), improves() and lower_bound(), and whether the search ends
/// at the first goal selected

template< class W >
struct GraphRule : W {

 template< class C > explicit GraphRule( const C & c ) : W( c.rule ) {}

 /// A* and weighted A* end at the first goal selected
 [[nodiscard]] static constexpr bool stop_at_selected( void ) noexcept {
  return( true );
  }

 };  // end( struct( GraphRule ) )

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS GraphIncumbent ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the incumbent of a graph search: the goal of least g generated (with
/// SearchOptions::goal_at_generation), whose g ends the search when no
/// entry of OPEN can improve it, and the goal selected, which ends it

template< class NodeT >
struct GraphIncumbent {

 template< class C > explicit GraphIncumbent( const C & ) noexcept {}

 [[nodiscard]] bool known( void ) const noexcept { return( best ); }

 [[nodiscard]] auto cut( void ) const noexcept { return( best->g ); }

 /// the node of the solution: the goal selected, or the incumbent
 [[nodiscard]] NodeT * solution( void ) const noexcept {
  return( goal ? goal : best );
  }

 NodeT * best = nullptr;         ///< the goal of least g generated
 NodeT * goal = nullptr;         ///< the goal selected

 };  // end( struct( GraphIncumbent ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS GraphEval ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the eager evaluation of a graph search: the selected node is closed, its
/// expansion counted, and goal-tested, a goal ending the search when the
/// rule says so [see GraphRule::stop_at_selected()]

template< Domain D , class Observer >
class GraphEval {

 public:

 template< class C >
 explicit GraphEval( const C & c )
  : f_d( c.domain ) , f_obs( c.obs ) , f_id( c.worker ) {}

 template< class E , class Handle >
 Verdict on_select( E & e , const Handle & h ) {
  auto * n = h.node;
  n->closed = true;
  ++e.st.expanded;
  if( n->expanded )
   ++e.st.reexpanded;
  n->expanded = true;
  if constexpr( observes< Observer > )
   with_parent_state( f_d , *n , [ & ]( const state_t< D > * ps ) {
    f_obs.on_expand( f_id , n->state , n->g , n->h ,
                     e.rule.key( n->g , n->h ) , ps );
    } );
  if( f_d.is_goal( n->state ) ) {
   f_obs.on_solution( f_id , n->g );
   if( e.rule.stop_at_selected() ) {
    e.inc.goal = n;
    return( Verdict::solved );
    }
   }
  return( Verdict::expand );
  }

 private:

 const D & f_d;                  ///< the Domain
 Observer & f_obs;               ///< the observer
 unsigned f_id;                  ///< the worker

 };  // end( class( GraphEval ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS GraphChildren --------------------------*/
/*--------------------------------------------------------------------------*/
/// the two-phase expansion of a graph search: first the successors, with
/// the slots of their lookups in CLOSED prefetched, then their admission,
/// whose cache misses thus overlap; a new state is pushed, a cheaper path
/// to a known one reopens it [see Weight::improves()], any other is a
/// duplicate, and with SearchOptions::goal_at_generation a successor of
/// h = 0 that is a goal of g below the incumbent becomes the incumbent

template< Domain D , class NodeT , class Observer >
class GraphChildren {

 public:

 using State = state_t< D >;             ///< the state type
 using Cost = cost_t< D >;               ///< the cost type

 template< class C >
 explicit GraphChildren( const C & c )
  : f_d( c.domain ) , f_obs( c.obs ) , f_id( c.worker ) ,
    f_goal_at_generation( c.options.goal_at_generation ) {}

 template< class E , class Handle >
 void expand( E & e , const Handle & h ) {
  NodeT * n = h.node;
  f_kids.clear();
  const auto kid = [ & ]( const State & t , Cost c , Cost ht ,
                          std::uint8_t op ) {
   const std::uint64_t hash = f_d.hash( t );
   e.closed.prefetch( hash );
   f_kids.push_back( Kid{ t , c , ht , hash , op } );
   };
  for_each_child( f_d , n->state , n->h , n->op , kid );
  e.st.generated += f_kids.size();
  for( const Kid & k : f_kids ) {
   const Cost g = n->g + k.c;
   f_obs.on_generate( f_id , k.s , & n->state , g , k.h );
   auto [ m , fresh ] = e.closed.find_or_insert( k.s , k.hash , [ & ] {
    return( make_node< NodeT >( k.s , g , k.h , n , k.op ) );
    } );
   if( fresh )
    e.open.push( m , g , e.rule.key( g , k.h ) );
   else
    if( e.rule.improves( m->g , g , m->closed ,
                         [ & ] { return( n->h ); } , k.h ) ) {
     m->g = g;            // a cheaper path: reopen
     set_parent( *m , n , k.op );
     m->closed = false;
     e.open.push( m , g , e.rule.key( g , k.h ) );
     }
    else {
     ++e.st.duplicates;
     f_obs.on_duplicate( f_id , k.s , g );
     continue;
     }
   if( f_goal_at_generation && ( k.h == Cost( 0 ) ) &&
       ( ( ! e.inc.best ) || ( m->g < e.inc.best->g ) ) &&
       f_d.is_goal( k.s ) ) {
    e.inc.best = m;
    ++e.st.goals_generated;
    f_obs.on_solution( f_id , m->g );
    }
   }
  }

 private:

 /// a successor: its state, the cost of its edge, its h, its hash, the
 /// operator that generated it
 struct Kid {
  State s;
  Cost c;
  Cost h;
  std::uint64_t hash;
  std::uint8_t op;
  };

 const D & f_d;                  ///< the Domain
 Observer & f_obs;               ///< the observer
 unsigned f_id;                  ///< the worker
 bool f_goal_at_generation;      ///< the goal test of the successors
 std::vector< Kid > f_kids;      ///< the successors of a node

 };  // end( class( GraphChildren ) )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS GraphLimits ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the node limit of a graph search, on the stored nodes, tested after each
/// expansion [see SearchOptions::node_limit]

struct GraphLimits {

 template< class C >
 explicit GraphLimits( const C & c ) noexcept
  : f_limit( c.options.node_limit ) {}

 template< class E >
 [[nodiscard]] static std::optional< Outcome > waiting( E & ) noexcept {
  return( std::nullopt );
  }

 template< class E >
 [[nodiscard]] static std::optional< Outcome > before( E & ) noexcept {
  return( std::nullopt );
  }

 template< class E >
 [[nodiscard]] std::optional< Outcome > after( E & e ) const noexcept {
  if( f_limit && ( e.closed.stored() >= f_limit ) )
   return( Outcome::node_limit );
  return( std::nullopt );
  }

 private:

 std::size_t f_limit;            ///< the limit, 0 for none

 };  // end( struct( GraphLimits ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- STRUCT GraphPolicies -------------------------*/
/*--------------------------------------------------------------------------*/
/// the policies of a sequential graph search over the Domain D, with the
/// OPEN list OpenList, the places S of CLOSED, the rule W and the observer
/// Observer [see BestFirstEngine]

template< Domain D , class OpenList , ClosedSlots S , class W ,
          class Observer >
struct GraphPolicies {
 using Open = GraphOpen< OpenList , Observer >;
 using NodeT = typename Open::NodeT;
 using Closed = TableClosed< NodeT , S >;
 using Eval = GraphEval< D , Observer >;
 using Children = GraphChildren< D , NodeT , Observer >;
 using Rule = GraphRule< W >;
 using Inc = GraphIncumbent< NodeT >;
 using Keep = NoKeep;
 using Limits = GraphLimits;
 using Feed = NoFeed;
 using Shared = NoShared;
 using Report = NoReport;
 using Stats = SearchStats;
 };

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_GraphPolicies */

/*--------------------------------------------------------------------------*/
/*------------------------ End File GraphPolicies.h ------------------------*/
/*--------------------------------------------------------------------------*/
