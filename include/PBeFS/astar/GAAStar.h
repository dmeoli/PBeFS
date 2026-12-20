/*--------------------------------------------------------------------------*/
/*----------------------------- File GAAStar.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template GAAStar, the Generalized Adaptive A*
 * of Sun, Koenig and Yeoh (AAMAS 2008): a series of searches of A* on a
 * Domain whose costs, goals and start change between them, each with the
 * heuristic learned by the searches before it, which is kept consistent
 * after a decrease of the costs by a version of Dijkstra's algorithm on
 * the predecessors.
 *
 * After a search that finds a path of cost \f$ C \f$, each state \f$ s \f$
 * that it has expanded with the value \f$ g( s ) \f$ gets
 * \f[ h( s ) \leftarrow \max\{ h( s ) , C - g( s ) \} , \f]
 * the update (1) of Adaptive A* [see section 5.1 of the paper], which with
 * a consistent h is the value \f$ C - g( s ) \f$ itself, consistent again
 * and not below the h before it, so that the next search expands no more
 * states (up to the ties). A rise of a cost keeps h consistent, and so do
 * a move of the start and a goal removed; a goal added and a decrease of a
 * cost may not, and before the next search the consistency procedure of
 * figure 2 of the paper lowers h where needed, h being the larger of the
 * heuristic H of the Domain and of the value learned:
 *
 * \code{.unparsed}
 *  1  procedure CONSISTENCY()
 *  2     Q ← ∅
 *  3     for each goal t added do h(t) ← 0;  insert t in Q with key 0
 *  4     for each tail s, not a goal, of an edge whose cost decreased do
 *  5        if h(s) > min over the successors s' of s of c(s, s') + h(s')
 *              then h(s) ← that minimum;  insert s in Q with key h(s)
 *  6     while Q ≠ ∅ do
 *  7        s' ← the state of least key, removed from Q
 *  8        for each predecessor s, not a goal, of s' do
 *  9           if h(s) > c(s, s') + h(s') then
 * 10              h(s) ← c(s, s') + h(s');  insert s in Q with key h(s)
 * \endcode
 *
 * Line 5 checks all the edges out of s with their current costs, those
 * whose cost decreased among them, so that a decrease told twice, or one
 * that a later rise of the same edge has undone, is tested against the
 * cost the edge has; a state that has learned nothing has \f$ h = H \f$,
 * which is consistent if H is, and is neither lowered nor inserted, so that
 * the procedure touches only the states whose value was learned. The
 * update after a search is eager, on the states recorded as they are
 * expanded, where figure 1 of the paper defers it to the next use of each
 * state: both give the next search the same values. The searches are
 * those of AStar, kept with its structures from one search to the next
 * [see AStar::search()], on a view of the Domain whose heuristic is the
 * learned one.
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

#ifndef __PBeFS_GAAStar
 #define __PBeFS_GAAStar
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <cstdint>

#include <stdexcept>

#include <type_traits>

#include <vector>

#include "PBeFS/astar/AStar.h"

#include "PBeFS/astar/Domain.h"

#include "PBeFS/astar/LPAStar.h"

#include "PBeFS/astar/Modifications.h"

#include "PBeFS/astar/Node.h"

#include "PBeFS/astar/NodeTable.h"

#include "PBeFS/astar/Solution.h"

#include "PBeFS/core/SearchUtils.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS GAAStar ------------------------------*/
/*--------------------------------------------------------------------------*/
/// Generalized Adaptive A*: A* with a heuristic learned by the searches
/// before, kept consistent after the costs change
/** The first solve() is A* with the heuristic H of the Domain (which
 * GAAStar reads, and does not copy); then the caller changes the costs of
 * some edges, the goals or the start in the Domain, tells GAAStar of each
 * decrease of a cost by edge_changed( u , v , from , to ) and of each goal
 * added by goal_changed( t , true ) (or by take_events() on an EventLog of
 * the Domain, or by its on() when attached to the subject of an observable
 * Domain), and the next solve() searches from the initial state that the
 * Domain has then, with the heuristic learned [see the head of the file].
 * The rises of the costs, the goals removed and the moves of the start need
 * not be told. H must be consistent for every cost the edges take and with
 * the goals the Domain has at each search, and 0 on them; the h learned is
 * then consistent and admissible [see Theorem 1 of the paper and section
 * 6.8 of the manual], and the path of each solve() is optimal. Only a
 * search that finds a path teaches anything, so that after one that ends
 * unsolvable or at a limit h stays as it was. restart() forgets what was
 * learned. The counters of a Solution are those of its search of A*, but
 * relaxes, which counts the h lowered by the consistency procedure before
 * it, and seconds, which includes that procedure. The costs of the edges
 * must be positive, and the constructor throws std::invalid_argument if
 * the options give a weight other than 1. */

template< PredecessorDomain D >
class GAAStar {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using State = state_t< D >;                       ///< the state type
 using Cost = cost_t< D >;                         ///< the cost type
 using SolutionT = Solution< State , Cost >;       ///< the solution type

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the Domain (which must outlive the GAAStar)

 explicit GAAStar( const D & domain , const SearchOptions & options = {} )
  : f_domain( domain ) ,
    f_table( options.expected_nodes
             ? NodeTable< HNode >::slots_for( options.expected_nodes )
             : 1024 ) ,
    f_view( *this ) , f_astar( f_view , checked( options ) ) {
  f_astar.set_observer( f_rec );
  }

 GAAStar( const GAAStar & ) = delete;
 GAAStar & operator=( const GAAStar & ) = delete;

/*------------------------- OTHER INITIALIZATIONS --------------------------*/
 /// sets the flag of the searches [see AStar::set_stop()]

 void set_stop( const std::atomic< bool > * stop ) noexcept {
  f_astar.set_stop( stop );
  }

/*-------------------------------- SOLVING ---------------------------------*/
 /// the consistency procedure for the changes told, then A* from the
 /// initial state of the Domain with the heuristic learned, whose result
 /// updates it

 [[nodiscard]] SolutionT solve( void ) {
  Stopwatch clock;
  if( f_rebuilt )
   restart();
  const std::uint64_t lowered = consistency();
  f_rec.seen.clear();
  SolutionT sol = f_astar.search();
  if( sol.status == Status::solved )
   learn( sol.cost );
  sol.stats.relaxes = lowered;
  sol.stats.seconds = clock.seconds();
  return( sol );
  }

/*------------------------------ THE CHANGES -------------------------------*/
 /// tells that the cost of the edge ( u , v ) has changed from from to to,
 /// \f$ \infty \f$ standing for an absent edge: a decrease makes u a tail
 /// of line 4, a rise needs nothing

 void edge_changed( const State & u , const State & , Cost from , Cost to )
 {
  if( to < from )
   v_tails.push_back( u );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// tells that t has become a goal of the Domain (added) or no longer is,
 /// which needs nothing

 void goal_changed( const State & t , bool added ) {
  if( added )
   v_goals.push_back( t );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// edge_changed() for each change of an edge of the EventSource d (an
 /// EventLog of the Domain), and goal_changed() for each goal added or
 /// removed

 template< class E >
 void take_events( E & d ) requires EventSource< E > {
  d.drain_events( [ & ]( const auto & e ) {
   if constexpr( requires { e.from; } )
    edge_changed( e.u , e.v , e.from , e.to );
   else
    goal_changed( e.t , e.added );
   } );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// forgets the heuristic learned, so that the next solve() is A* with
 /// the heuristic of the Domain: in O(1), each state learned before being
 /// made new at its next use

 void restart( void ) {
  f_rebuilt = false;
  ++f_gen;
  f_learned = 0;
  v_tails.clear();
  v_goals.clear();
  }

/*------------------------- THE TYPED MODIFICATIONS ------------------------*/
 /// the observer of an observable Domain [see Modifications.h], attached
 /// to its subject: the falls of the costs and the goals added, told as by
 /// edge_changed() and goal_changed(); GAAStar has no function for the
 /// rises, the goals removed, the states blocked or freed and the moves of
 /// the start, which need nothing, so that a Domain whose costs only rise
 /// [see CostChanges] tells it none of its changes

 void on( const EdgeCostLowered< State , Cost > & e )
  requires( cost_changes_of< D >() != CostChanges::increase_only ) {
  edge_changed( e.h.u , e.h.v , e.from , e.to );
  }

 /// a goal added [see on( EdgeCostLowered )]

 void on( const GoalAdded< State > & e ) { goal_changed( e.t , true ); }

 /// anything of the Domain may have changed: restart() at the next solve()

 void on( const ADS::mod::Rebuilt & ) noexcept { f_rebuilt = true; }

/*-------------------------------- QUERIES ---------------------------------*/
 /// the heuristic of s for the next search: the larger of that of the
 /// Domain and of the value learned, if any

 [[nodiscard]] Cost heuristic( const State & s ) const {
  return( h_of( s , Cost( f_domain.heuristic( s ) ) ) );
  }

 /// the number of the states whose value has been learned since the last
 /// restart(), the lowered ones included

 [[nodiscard]] std::size_t learned( void ) const noexcept {
  return( f_learned );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 /// a state with its learned h and the search it was learned in
 struct HNode {
  State state;
  Cost h;
  std::uint32_t gen;                              // ... of restart()
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the Domain with the heuristic learned, searched by AStar

 class View {

  public:

  using state_type = State;                        ///< the state type
  using cost_type = Cost;                          ///< the cost type

  /// constructor, taking the GAAStar

  explicit View( const GAAStar & g ) : f_g( & g ) {}

  /// the initial state of the Domain

  [[nodiscard]] State initial_state( void ) const {
   return( f_g->f_domain.initial_state() );
   }

  /// whether s is a goal of the Domain

  [[nodiscard]] bool is_goal( const State & s ) const {
   return( f_g->f_domain.is_goal( s ) );
   }

  /// the hash of s in the Domain

  [[nodiscard]] std::uint64_t hash( const State & s ) const {
   return( f_g->f_domain.hash( s ) );
   }

  /// the heuristic learned of s [see GAAStar::heuristic()]

  [[nodiscard]] Cost heuristic( const State & s ) const {
   return( f_g->heuristic( s ) );
   }

  /// the successors of s in the Domain with the heuristic learned, the
  /// Domain being given its own heuristic of s

  template< class F >
  void for_each_successor( const State & s , Cost , F && f ) const {
   f_g->f_domain.for_each_successor( s ,
                                     Cost( f_g->f_domain.heuristic( s ) ) ,
                                     [ & ]( const State & t , Cost c ,
                                            Cost ht ) {
    f( t , c , f_g->h_of( t , ht ) );
    } );
   }

  private:

  const GAAStar * f_g;                             ///< the GAAStar

  };  // end( class( View ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// a state expanded by the search, with its g and the h it had
 struct Seen {
  State s;
  Cost g;
  Cost h;
  };

 /// the observer of the searches of A*, which records the states expanded
 struct Recorder {
  std::vector< Seen > seen;                       ///< the states expanded
  void on_start( unsigned ) noexcept {}
  void on_finish( void ) noexcept {}
  template< class... A >
  void on_expand( unsigned , const State & s , Cost g , Cost h , A && ... ) {
   seen.push_back( Seen{ s , g , h } );
   }
  template< class... A > void on_generate( A && ... ) noexcept {}
  template< class... A > void on_duplicate( A && ... ) noexcept {}
  template< class... A > void on_open_push( A && ... ) noexcept {}
  template< class... A > void on_open_pop( A && ... ) noexcept {}
  template< class... A > void on_message( A && ... ) noexcept {}
  template< class... A > void on_threshold( A && ... ) noexcept {}
  template< class... A > void on_update( A && ... ) noexcept {}
  template< class... A > void on_solution( A && ... ) noexcept {}
  template< class... A > void on_evaluate( A && ... ) noexcept {}
  template< class... A > void on_branch( A && ... ) noexcept {}
  template< class... A > void on_prune( A && ... ) noexcept {}
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 /// the options, or std::invalid_argument if they give a weight
 static const SearchOptions & checked( const SearchOptions & o ) {
  if( o.weight != 1 )
   throw( std::invalid_argument( "GAAStar: no weight" ) );
  return( o );
  }

 // the node of s learned since the last restart(), nullptr if none
 HNode * find( const State & s ) const {
  HNode * n = f_table.find( s , f_domain.hash( s ) );
  return( ( n && ( n->gen == f_gen ) ) ? n : nullptr );
  }

 // the node of s, created or made new with the value h if s has learned
 // nothing since the last restart()
 HNode * node( const State & s , Cost h ) {
  auto [ n , fresh ] = f_table.find_or_insert( s , f_domain.hash( s ) ,
                                               [ & ] {
   HNode * x = f_pool.allocate();
   *x = HNode{ s , h , f_gen };
   return( x );
   } );
  if( fresh || ( n->gen != f_gen ) ) {
   n->h = h;
   n->gen = f_gen;
   ++f_learned;
   }
  return( n );
  }

 // the heuristic of s, whose heuristic in the Domain is hd: the larger of
 // hd and of the value learned
 Cost h_of( const State & s , Cost hd ) const {
  const HNode * n = find( s );
  return( ( n && ( hd < n->h ) ) ? n->h : hd );
  }

 // inserts n in Q with the key h( n )
 void push( HNode * n ) { f_q.push( n , LPAKey< Cost >{ n->h , n->h } ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the update (1) after a search of cost c, on the states it expanded
 void learn( Cost c ) {
  for( const Seen & x : f_rec.seen ) {
   Cost v = x.h;
   if( ( x.g < c ) && ( v < Cost( c - x.g ) ) )
    v = Cost( c - x.g );
   HNode * n = node( x.s , v );
   if( n->h < v )
    n->h = v;
   }
  }

 // CONSISTENCY [see lines 1 to 10], returning the h lowered
 std::uint64_t consistency( void ) {
  std::uint64_t lowered = 0;
  f_q.clear();
  for( const State & t : v_goals )                       // line 3
   if( f_domain.is_goal( t ) ) {
    HNode * n = node( t , Cost( 0 ) );
    if( n->h != Cost( 0 ) ) {
     n->h = Cost( 0 );
     ++lowered;
     }
    push( n );
    }
  v_goals.clear();
  for( const State & s : v_tails ) {                     // lines 4 and 5
   HNode * n = find( s );
   if( ! n || f_domain.is_goal( s ) )
    continue;
   Cost m = infinite_cost< Cost >();
   f_domain.for_each_successor( s , Cost( f_domain.heuristic( s ) ) ,
                                [ & ]( const State & t , Cost c , Cost ht ) {
    m = std::min( m , add_cost( c , h_of( t , ht ) ) );
    } );
   if( m < n->h ) {
    n->h = m;
    ++lowered;
    push( n );
    }
   }
  v_tails.clear();
  while( ! f_q.empty() ) {                               // lines 6 to 10
   const auto e = f_q.top();
   f_q.pop();
   HNode * u = e.x;
   if( ! ( e.k.k1 == u->h ) )                       // a stale entry
    continue;
   f_domain.for_each_predecessor( u->state , [ & ]( const State & s ,
                                                    Cost c ) {
    HNode * p = find( s );
    if( ! p || f_domain.is_goal( s ) )
     return;
    const Cost x = add_cost( c , u->h );
    if( x < p->h ) {
     p->h = x;
     ++lowered;
     push( p );
     }
    } );
   }
  return( lowered );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const D & f_domain;                                 ///< the Domain
 NodePool< HNode > f_pool;                           ///< the states learned
 mutable NodeTable< HNode > f_table;                 ///< their table
 LPAHeap< HNode * , Cost > f_q;                      ///< the queue Q
 std::vector< State > v_tails;                       ///< of line 4
 std::vector< State > v_goals;                       ///< of line 3
 std::size_t f_learned = 0;                          ///< states learned
 std::uint32_t f_gen = 0;                            ///< ... of restart()
 bool f_rebuilt = false;                             ///< restart() to do
 Recorder f_rec;                                     ///< the expansions
 View f_view;                                        ///< the Domain seen
 AStar< View , astar_open_t< View > , ClosedSlots::index , Recorder >
  f_astar;                                           ///< the searches

 };  // end( class( GAAStar ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_GAAStar */

/*--------------------------------------------------------------------------*/
/*--------------------------- End File GAAStar.h ---------------------------*/
/*--------------------------------------------------------------------------*/
