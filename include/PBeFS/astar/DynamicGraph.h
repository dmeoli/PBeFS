/*--------------------------------------------------------------------------*/
/*--------------------------- File DynamicGraph.h --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template DynamicGraph, which implements the
 * EventDomain concept [see Domain.h] for a directed graph whose arcs change
 * their costs, whose nodes are blocked and freed and whose goals change,
 * as the gridworlds of the experiments of Koenig, Likhachev and Furcy (AIJ
 * 2004, section 7), and tells each change as an event to the incremental
 * searches.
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

#ifndef __PBeFS_DynamicGraph
 #define __PBeFS_DynamicGraph
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <cstddef>

#include <cstdint>

#include <cstdlib>
#include <numbers>

#include <stdexcept>
#include <type_traits>

#include <utility>

#include <vector>

#include "PBeFS/astar/Domain.h"

#include "PBeFS/astar/Modifications.h"

#include "PBeFS/astar/Node.h"

#include "PBeFS/core/SearchUtils.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS DynamicGraph ---------------------------*/
/*--------------------------------------------------------------------------*/
/// a directed graph whose arc costs, blocked nodes and goals change
/** The nodes are \f$ 0 , \ldots , n - 1 \f$, the arcs are numbered in the
 * order in which they are added, and an arc costs its own cost unless one
 * of its ends is blocked, when it is absent (of cost \f$ \infty \f$). The
 * heuristic is the distance to the nearest goal times scale() if the nodes
 * have positions, given by set_position(), the Manhattan distance or, with
 * set_diagonal(), the octile one, and a value per node
 * otherwise (0 unless set_heuristic() gives it); since an incremental
 * search computes the h of a state once, a goal set changing under the
 * Manhattan distances asks for the fixed set of set_heuristic_goals(), the
 * union of the goals of every search, so that h stays consistent and 0 on
 * the goals of each of them. pairwise_heuristic() is
 * the distance between two nodes times scale(). Every change of
 * set_cost(), set_blocked() and set_goal() is recorded, coalesced per arc
 * and per goal, and drain_events() hands the net changes to an incremental
 * search [see EventDomain]. The same changes, and set_start(), are told
 * at once to the observers of the subject of the policy Obs of ADS as
 * typed modifications [see Modifications.h], coalesced within a batch
 * (ADS::batch( g )); with ADS::NoObservers, the default, the graph has no
 * subject and no code for them. grid() builds the four-connected
 * gridworlds with arcs both ways between adjacent cells, or the gridworld
 * of the cells of a map with 4 or 8 moves, whose changed cells set_cell()
 * turns into changes of arcs, and gridworld() and perturb() build those
 * of the experiments of Koenig, Likhachev and Furcy and their changes. */

template< class Cost = int , class Obs = ADS::NoObservers >
class DynamicGraph {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using state_type = std::uint32_t;                     ///< a node
 using cost_type = Cost;                               ///< the cost type
 /// the typed modifications that the graph tells
 using modifications = DomainModifications< state_type , Cost >;
 /// the subject of the policy Obs
 using Subject = typename DomainSubject< Obs , modifications >::Subject;

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor of n nodes, no arc and no goal, the start being s

 DynamicGraph( std::size_t n , state_type s )
  : f_start( s ) , v_out( n ) , v_in( n ) , v_blocked( n , 0 ) ,
    v_goal( n , 0 ) , v_gpend( n , -1 ) , v_h( n , Cost( 0 ) ) {
  if( s >= n )
   throw( std::invalid_argument( "DynamicGraph: no such start" ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the four-connected gridworld of w by h cells, the cell ( x , y ) being
 /// the node \f$ y w + x \f$ at the position ( x , y ), with an arc of cost
 /// c from each cell to each adjacent one, added up, left, right and down
 /// for each cell in increasing order, the start s and no goal

 [[nodiscard]] static DynamicGraph grid( int w , int h , Cost c ,
                                         state_type s = 0 ) {
  DynamicGraph g( std::size_t( w ) * std::size_t( h ) , s );
  g.add_grid( w , h , 4 , [ & ]( int , int , int , int ) { return( c ); } );
  return( g );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the gridworld of the cells of the map m with 4 or 8 moves
 /** The map has width(), height(), the cost( x , y ) of a cell (0 if it is
  * blocked or out of the map) and min_cost(), as a GridMap [see Grid.h].
  * The cell ( x , y ) is the node \f$ y w + x \f$ at the position
  * ( x , y ), and an arc goes from each cell to each adjacent one, added
  * up, left, right and down, then to the corners with 8 moves, for each
  * cell in increasing order; it costs as the move of GridAdjacency, i.e.,
  * the cost of the cell it leaves, times \f$ \sqrt{2} \f$ to a corner,
  * and \f$ \infty \f$ if an end is blocked or if it goes to a corner
  * cutting a blocked cell, unless cut_corners. The scale is min_cost() and
  * the diagonal \f$ \sqrt{2} \f$ with 8 moves, so that the heuristic is
  * that of Grid; the start is s, and there is no goal. A cell of m changed
  * afterwards is told by set_cell(). With 8 moves, Cost must be a floating
  * type. */

 template< class Map >
 [[nodiscard]] static DynamicGraph grid( const Map & m , int moves ,
                                         state_type s = 0 ,
                                         bool cut_corners = false ) {
  if( ( moves != 4 ) && ( moves != 8 ) )
   throw( std::invalid_argument( "DynamicGraph::grid: 4 or 8 moves" ) );
  if( ( moves == 8 ) && ! std::is_floating_point_v< Cost > )
   throw( std::invalid_argument( "DynamicGraph::grid: 8 moves need a "
                                 "floating cost" ) );
  const int w = m.width() , h = m.height();
  DynamicGraph g( std::size_t( w ) * std::size_t( h ) , s );
  g.f_w = w;
  g.f_moves = moves;
  g.f_cut = cut_corners;
  g.add_grid( w , h , moves , [ & ]( int x , int y , int u , int v ) {
   return( g.move_cost( m , x , y , u , v ) );
   } );
  g.set_scale( Cost( m.min_cost() ) );
  if( moves == 8 )
   g.set_diagonal( Cost( std::numbers::sqrt2 ) );
  return( g );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// a gridworld of the experiments of Koenig, Likhachev and Furcy (AIJ
 /// 2004, section 7): grid( w , w ) with the start and the goal drawn
 /// uniformly from the cells by gen, the arcs of cost 1 or 2 drawn
 /// uniformly if block is 0, and of cost 1 with each cell but those two
 /// blocked with probability block otherwise [see random_below() and
 /// random_unit()]; the changes of the construction are not recorded

 template< class Gen >
 [[nodiscard]] static DynamicGraph gridworld( int w , double block ,
                                              Gen & gen ) {
  const auto n = std::uint64_t( w ) * std::uint64_t( w );
  const auto s = state_type( random_below( gen , n ) );
  const auto t = state_type( random_below( gen , n ) );
  auto g = grid( w , w , Cost( 1 ) , s );
  for( std::size_t e = 0 ; e < g.edges() ; ++e )
   g.v_cost[ e ] = block > 0 ? Cost( 1 )
                             : Cost( 1 + random_below( gen , 2 ) );
  g.set_goal( t , true );
  for( state_type v = 0 ; v < n ; ++v )
   if( ( v != s ) && ( v != t ) && ( random_unit( gen ) < block ) )
    g.set_blocked( v , true );
  g.drain_events( []( const auto & ) {} );
  return( g );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the changes of an episode of those experiments: if blocks is 0, a
 /// fraction frac of the arcs, drawn with replacement, given a cost of 1
 /// or 2; otherwise blocks free cells blocked and as many blocked cells
 /// freed, never the start nor a goal (there must be that many)

 template< class Gen >
 void perturb( double frac , int blocks , Gen & gen ) {
  if( blocks == 0 ) {
   const auto k = std::size_t( frac * double( edges() ) + 0.5 );
   for( std::size_t j = 0 ; j < k ; ++j )
    set_cost( std::size_t( random_below( gen , edges() ) ) ,
              Cost( 1 + random_below( gen , 2 ) ) );
   return;
   }
  for( const bool want : { true , false } )
   for( int j = 0 ; j < blocks ; ) {
    const auto v = state_type( random_below( gen , size() ) );
    if( ( blocked( v ) == want ) || ( v == f_start ) || is_goal( v ) )
     continue;
    set_blocked( v , want );
    ++j;
    }
  }

/*------------------------------ THE CHANGES -------------------------------*/
 /// adds the arc ( u , v ) of cost c, returning its index; not recorded as
 /// a change

 std::size_t add_edge( state_type u , state_type v , Cost c ) {
  if( ( u >= size() ) || ( v >= size() ) || ( c < 0 ) )
   throw( std::invalid_argument( "DynamicGraph::add_edge: bad arc" ) );
  const std::size_t e = v_tail.size();
  v_tail.push_back( u );
  v_head.push_back( v );
  v_cost.push_back( c );
  v_epend.push_back( -1 );
  v_out[ u ].push_back( e );
  v_in[ v ].push_back( e );
  return( e );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the cost of the arc e to c, \f$ \infty \f$ removing it

 void set_cost( std::size_t e , Cost c ) {
  const Cost from = cost( e );
  v_cost[ e ] = c;
  changed( e , from );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the cell ( x , y ) of the map m of grid() changed
 /** Sets, with set_cost(), the costs of the arcs out of the cell, into it
  * and, with 8 moves and no corner cutting, of the moves to a corner that
  * cut it, as they are with the map as it is now; only those whose cost
  * changes are recorded. The cost of a free cell must not be below the
  * min_cost() of the map grid() was built from, for which the heuristic
  * was made. */

 template< class Map >
 void set_cell( const Map & m , int x , int y ) {
  if( ( f_moves == 0 ) || ( m.width() != f_w ) ||
      ( std::size_t( m.width() ) * std::size_t( m.height() ) != size() ) )
   throw( std::invalid_argument( "DynamicGraph::set_cell: not the map of "
                                 "the grid" ) );
  const auto node = [ & ]( int a , int b ) {
   return( state_type( std::size_t( b ) * std::size_t( f_w ) +
                       std::size_t( a ) ) );
   };
  const auto update = [ & ]( std::size_t e ) {
   const int tx = int( v_tail[ e ] % state_type( f_w ) ) ,
             ty = int( v_tail[ e ] / state_type( f_w ) ) ,
             hx = int( v_head[ e ] % state_type( f_w ) ) ,
             hy = int( v_head[ e ] / state_type( f_w ) );
   const Cost c = move_cost( m , tx , ty , hx , hy );
   if( c != v_cost[ e ] )
    set_cost( e , c );
   };
  const state_type u = node( x , y );
  for( const std::size_t e : v_out[ u ] )
   update( e );
  for( const std::size_t e : v_in[ u ] )
   update( e );
  if( ( f_moves == 4 ) || f_cut )
   return;
  for( const int a : { -1 , 1 } )               // the corners that cut it
   for( const int b : { -1 , 1 } ) {
    const int ax = x + a , by = y + b;
    if( ( ax < 0 ) || ( by < 0 ) || ( ax >= f_w ) ||
        ( std::size_t( by ) * std::size_t( f_w ) >= size() ) )
     continue;
    const state_type p = node( ax , y ) , q = node( x , by );
    for( const std::size_t e : v_out[ p ] )
     if( v_head[ e ] == q )
      update( e );
    for( const std::size_t e : v_out[ q ] )
     if( v_head[ e ] == p )
      update( e );
    }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the subject of the observers, to attach them (with ADS::Dynamic<>)
 /// and for ADS::batch()

 [[nodiscard]] Subject & subject( void ) noexcept {
  return( f_sub.subject() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// blocks the node s (b true) or frees it: the arcs into it and out of it
 /// are absent while it is blocked

 void set_blocked( state_type s , bool b ) {
  if( bool( v_blocked[ s ] ) == b )
   return;
  std::vector< std::pair< std::size_t , Cost > > before;
  for( const std::size_t e : v_out[ s ] )
   before.emplace_back( e , cost( e ) );
  for( const std::size_t e : v_in[ s ] )
   before.emplace_back( e , cost( e ) );
  v_blocked[ s ] = b;
  if( b ) {
   if( f_sub.template wants< StateBlocked< state_type > >() )
    f_sub.tell( StateBlocked< state_type >{ s } );
   }
  else
   if( f_sub.template wants< StateFreed< state_type > >() )
    f_sub.tell( StateFreed< state_type >{ s } );
  for( const auto & [ e , from ] : before )
   changed( e , from );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// makes t a goal (b true) or no longer one

 void set_goal( state_type t , bool b ) {
  if( bool( v_goal[ t ] ) == b )
   return;
  if( v_gpend[ t ] < 0 ) {
   v_gpend[ t ] = int( v_gev.size() );
   v_gev.push_back( { t , ! b } );
   }
  v_goal[ t ] = b;
  if( b ) {
   if( f_sub.template wants< GoalAdded< state_type > >() )
    f_sub.tell( GoalAdded< state_type >{ { t , true } } );
   }
  else
   if( f_sub.template wants< GoalRemoved< state_type > >() )
    f_sub.tell( GoalRemoved< state_type >{ { t , false } } );
  if( b )
   v_goals.push_back( t );
  else
   v_goals.erase( std::find( v_goals.begin() , v_goals.end() , t ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// calls f( EdgeCostChanged ) for each arc whose cost differs from the
 /// one at the last call, and f( GoalChanged ) for each node that became
 /// or stopped being a goal since then, and forgets the changes

 template< class F >
 void drain_events( F && f ) {
  for( const auto & [ e , from ] : v_eev ) {
   v_epend[ e ] = -1;
   const Cost to = cost( e );
   if( to != from )
    f( EdgeCostChanged< state_type , Cost >{ v_tail[ e ] , v_head[ e ] ,
                                             from , to } );
   }
  v_eev.clear();
  for( const auto & [ t , was ] : v_gev ) {
   v_gpend[ t ] = -1;
   if( bool( v_goal[ t ] ) != was )
    f( GoalChanged< state_type >{ t , bool( v_goal[ t ] ) } );
   }
  v_gev.clear();
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// gives the node s the position ( x , y ) of the distances

 void set_position( state_type s , int x , int y ) {
  if( v_x.empty() ) {
   v_x.assign( size() , 0 );
   v_y.assign( size() , 0 );
   }
  v_x[ s ] = x;
  v_y[ s ] = y;
  }

 /// the factor of the distances, 1 by default

 void set_scale( Cost c ) { f_scale = c; }

 /// the cost of a diagonal step over that of a straight one in the
 /// distances: 2 by default, i.e., the Manhattan distance, and
 /// \f$ \sqrt{2} \f$ for the octile distance of the moves to a corner

 void set_diagonal( Cost r ) { f_diag = r; }

 /// makes s the start, told as TargetMoved: the robot of D* Lite moves,
 /// which DStarLite and HDDStarLite repair, while the forward searches
 /// keep the start they were built with

 void set_start( state_type s ) {
  if( s >= size() )
   throw( std::invalid_argument( "DynamicGraph: no such start" ) );
  if( ( s != f_start ) &&
      f_sub.template wants< TargetMoved< state_type > >() )
   f_sub.tell( TargetMoved< state_type >{ f_start , s } );
  f_start = s;
  }

 /// the distances to the nodes t instead of the goals

 void set_heuristic_goals( std::vector< state_type > t ) {
  v_href = std::move( t );
  f_href = true;
  }

 /// gives the node s the heuristic h, when the nodes have no position

 void set_heuristic( state_type s , Cost h ) { v_h.at( s ) = h; }

/*------------------------- METHODS OF THE DOMAIN --------------------------*/
 /// the start

 [[nodiscard]] state_type initial_state( void ) const noexcept {
  return( f_start );
  }

 /// true if s is a goal

 [[nodiscard]] bool is_goal( state_type s ) const noexcept {
  return( v_goal[ s ] );
  }

 /// the hash of a node: its index, mixed

 [[nodiscard]] std::uint64_t hash( state_type s ) const noexcept {
  return( ADS::splitmix64( s ) );
  }

 /// the distance to the nearest goal times the scale, or the value given

 [[nodiscard]] Cost heuristic( state_type s ) const noexcept {
  if( v_x.empty() )
   return( v_h[ s ] );
  const auto & ts = f_href ? v_href : v_goals;
  Cost best = ts.empty() ? Cost( 0 ) : infinite_cost< Cost >();
  for( const state_type t : ts )
   best = std::min( best , pairwise_heuristic( s , t ) );
  return( best );
  }

 /// the distance between s and t times the scale, 0 if the nodes have
 /// no position: \f$ ( \max\{ a , b \} + ( r - 1 ) \min\{ a , b \} )
 /// \sigma \f$, \f$ a \f$ and \f$ b \f$ being the differences of the
 /// columns and of the rows, \f$ r \f$ the diagonal and \f$ \sigma \f$
 /// the scale

 [[nodiscard]] Cost pairwise_heuristic( state_type s , state_type t ) const
  noexcept {
  if( v_x.empty() )
   return( Cost( 0 ) );
  const int a = std::abs( v_x[ s ] - v_x[ t ] ) ,
            b = std::abs( v_y[ s ] - v_y[ t ] );
  return( Cost( ( Cost( std::max( a , b ) ) +
                  ( f_diag - Cost( 1 ) ) * Cost( std::min( a , b ) ) ) *
                f_scale ) );
  }

 /// calls f( v , c , h( v ) ) for each arc ( s , v ) present, of cost c

 template< class F >
 void for_each_successor( state_type s , Cost , F && f ) const {
  for( const std::size_t e : v_out[ s ] ) {
   const Cost c = cost( e );
   if( c != infinite_cost< Cost >() )
    f( v_head[ e ] , c , heuristic( v_head[ e ] ) );
   }
  }

 /// calls f( u , c ) for each arc ( u , s ) present, of cost c

 template< class F >
 void for_each_predecessor( state_type s , F && f ) const {
  for( const std::size_t e : v_in[ s ] ) {
   const Cost c = cost( e );
   if( c != infinite_cost< Cost >() )
    f( v_tail[ e ] , c );
   }
  }

/*---------------------- FEATURES FOR ZOBRIST HASHING ----------------------*/
 /// the number of features: one per node

 [[nodiscard]] std::size_t num_features( void ) const noexcept {
  return( size() );
  }

 /// calls f( s ), the only feature of s

 template< class F >
 void for_each_feature( state_type s , F && f ) const {
  f( std::size_t( s ) );
  }

 /// the perfect hash: the node

 [[nodiscard]] std::uint64_t perfect_hash( state_type s ) const noexcept {
  return( s );
  }

/*-------------------------------- QUERIES ---------------------------------*/
 /// the number of nodes

 [[nodiscard]] std::size_t size( void ) const noexcept {
  return( v_out.size() );
  }

 /// the number of arcs

 [[nodiscard]] std::size_t edges( void ) const noexcept {
  return( v_tail.size() );
  }

 /// the tail of the arc e

 [[nodiscard]] state_type tail( std::size_t e ) const {
  return( v_tail[ e ] );
  }

 /// the head of the arc e

 [[nodiscard]] state_type head( std::size_t e ) const {
  return( v_head[ e ] );
  }

 /// the cost of the arc e, \f$ \infty \f$ if absent or an end is blocked

 [[nodiscard]] Cost cost( std::size_t e ) const {
  if( v_blocked[ v_tail[ e ] ] || v_blocked[ v_head[ e ] ] )
   return( infinite_cost< Cost >() );
  return( v_cost[ e ] );
  }

 /// whether s is blocked

 [[nodiscard]] bool blocked( state_type s ) const { return( v_blocked[ s ] ); }

 /// the goals

 [[nodiscard]] const std::vector< state_type > & goals( void ) const {
  return( v_goals );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 // the arc e changed, its cost having been from before: recorded for
 // drain_events(), and told to the observers
 void changed( std::size_t e , Cost from ) {
  using R = EdgeCostRaised< state_type , Cost >;
  using W = EdgeCostLowered< state_type , Cost >;
  if constexpr( DomainSubject< Obs , modifications >::template listened< R >
                || DomainSubject< Obs , modifications >::template
                   listened< W > )
   if( f_sub.template wants< R >() || f_sub.template wants< W >() )
    tell_edge( v_tail[ e ] , v_head[ e ] , from , cost( e ) ,
               [ & ]( const auto & x ) { f_sub.tell( x ); } );
  if( v_epend[ e ] < 0 ) {
   v_epend[ e ] = int( v_eev.size() );
   v_eev.emplace_back( e , from );
   }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // adds the arcs of the gridworld of w by h cells with the given moves
 // [see grid()], cost( x , y , u , v ) being the cost of the arc from
 // ( x , y ) to ( u , v ), and gives each cell its position
 template< class C >
 void add_grid( int w , int h , int moves , C && cost ) {
  static constexpr int dx[ 8 ] = { 0 , -1 , 1 , 0 , -1 , 1 , -1 , 1 };
  static constexpr int dy[ 8 ] = { -1 , 0 , 0 , 1 , -1 , -1 , 1 , 1 };
  for( int y = 0 ; y < h ; ++y )
   for( int x = 0 ; x < w ; ++x ) {
    const state_type u = state_type( y * w + x );
    set_position( u , x , y );
    for( int k = 0 ; k < moves ; ++k ) {
     const int nx = x + dx[ k ] , ny = y + dy[ k ];
     if( ( nx >= 0 ) && ( ny >= 0 ) && ( nx < w ) && ( ny < h ) )
      add_edge( u , state_type( ny * w + nx ) , cost( x , y , nx , ny ) );
     }
    }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the cost of the move from the cell ( x , y ) of m to the adjacent cell
 // ( u , v ) [see grid()]
 template< class Map >
 Cost move_cost( const Map & m , int x , int y , int u , int v ) const {
  const int c = m.cost( x , y );
  if( ( c == 0 ) || ( m.cost( u , v ) == 0 ) )
   return( infinite_cost< Cost >() );
  if( ( u == x ) || ( v == y ) )
   return( Cost( c ) );
  if( ! f_cut && ( ( m.cost( u , y ) == 0 ) || ( m.cost( x , v ) == 0 ) ) )
   return( infinite_cost< Cost >() );
  return( Cost( Cost( c ) * std::numbers::sqrt2 ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 state_type f_start;                                   ///< the start
 Cost f_scale = Cost( 1 );                         ///< of the distances
 Cost f_diag = Cost( 2 );                          ///< a diagonal step
 int f_w = 0;                                  ///< the columns of grid()
 int f_moves = 0;                              ///< the moves of grid()
 bool f_cut = false;                           ///< grid() cuts corners
 std::vector< state_type > v_tail;                     ///< the tails
 std::vector< state_type > v_head;                     ///< the heads
 std::vector< Cost > v_cost;                           ///< the costs
 std::vector< std::vector< std::size_t > > v_out;      ///< arcs out
 std::vector< std::vector< std::size_t > > v_in;       ///< arcs in
 std::vector< char > v_blocked;                        ///< blocked nodes
 std::vector< char > v_goal;                           ///< goal nodes
 std::vector< state_type > v_goals;                    ///< the goals
 std::vector< int > v_epend;                   ///< place in v_eev, or -1
 std::vector< int > v_gpend;                   ///< place in v_gev, or -1
 std::vector< std::pair< std::size_t , Cost > > v_eev; ///< arcs changed
 std::vector< std::pair< state_type , bool > > v_gev;  ///< goals changed
 std::vector< int > v_x;                               ///< the columns
 std::vector< int > v_y;                               ///< the rows
 std::vector< Cost > v_h;                      ///< the heuristic, by node
 std::vector< state_type > v_href;             ///< the goals of h
 bool f_href = false;                          ///< v_href given
 ADS_NO_UNIQUE_ADDRESS DomainSubject< Obs , modifications > f_sub;
                                               ///< of the observers

 };  // end( class( DynamicGraph ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_DynamicGraph */

/*--------------------------------------------------------------------------*/
/*------------------------ End File DynamicGraph.h -------------------------*/
/*--------------------------------------------------------------------------*/
