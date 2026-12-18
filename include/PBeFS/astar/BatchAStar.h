/*--------------------------------------------------------------------------*/
/*--------------------------- File BatchAStar.h ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template BatchAStar, the batch weighted A*:
 * A* that takes the \f$ K \f$ best nodes of OPEN at each cycle, expands
 * them all, and computes the heuristic of their new successors in one
 * batch, with the f of a node \f$ g + w h \f$.
 *
 * With the notation of the page "Best-first search and A*" of the
 * documentation, \f$ K \ge 1 \f$ and \f$ w \ge 1 \f$:
 *
 * \code{.unparsed}
 *  1  procedure BATCHA*(s₀, K, w)
 *  2     CLOSED ← {s₀};  OPEN ← {(g(s₀) + w h(s₀), s₀)};  z ← ∞
 *  3     while OPEN has a node of f < z do
 *  4        B ← the (at most) K first nodes of OPEN of f < z, removed
 *  5        N ← ∅
 *  6        for each u ∈ B, closed, do
 *  7           if u is a goal then z ← min(z, g(u)), recording u;  continue
 *  8           for each successor v of u, g' ← g(u) + c(u, v) do
 *  9              if v ∉ CLOSED then add v to CLOSED and to N
 * 10              else if g' < g(v) then v is not closed
 * 11              else continue
 * 12              g(v) ← g';  parent(v) ← u
 * 13        compute h(v) for all the v ∈ N at once
 * 14        push in OPEN the nodes of lines 9 and 10 of f < z
 * 15     return the path to the goal of cost z, if z < ∞
 * \endcode
 *
 * With \f$ K = 1 \f$ the search is A* with the heuristic \f$ w h \f$: the
 * first goal selected sets \f$ z \f$ to its \f$ f \f$, which no node of
 * OPEN is below, and the loop ends. With \f$ K > 1 \f$ a goal may be
 * selected together with nodes of smaller f, whose expansions can still
 * lead to a cheaper goal, which is why the goal does not stop the search
 * at once; at the end every node of \f$ f < z \f$ has been expanded, so
 * that with \f$ w = 1 \f$ and \f$ h \f$ admissible \f$ z \f$ is optimal
 * whatever \f$ K \f$, and with \f$ w > 1 \f$ it is at most \f$ w \f$
 * times the optimum, since a node of the optimal path either is expanded or
 * has \f$ g + w h \le w C^* \f$ not below \f$ z \f$. A larger \f$ K \f$
 * expands more nodes, those of the last batch beyond the optimum, but calls
 * the heuristic \f$ K \f$ times less often.
 * This is the batch weighted A* by which Agostinelli et al. (2019) search
 * with a learned heuristic, written there with \f$ f = \lambda g + h \f$,
 * i.e., \f$ w = 1 / \lambda \f$.
 *
 * Line 13 calls heuristic_batch() of a BatchHeuristicDomain once per
 * cycle, on the new states only (a duplicate keeps the h it has); on
 * another Domain, the h given by for_each_successor is used, and the search
 * differs from A* only by the order of the expansions.
 *
 * With an Executor [see BatchAStar::set_executor()], the successors of the
 * nodes of a batch that are not goals are generated at once by
 * \f$ p \f$ workers, the caller among them, p being the concurrency() of
 * the Executor (at most the size of the batch), each with its index in
 * \f$ [ 0 , p ) \f$ [see WorkerDomain]; lines 7 to 12 then run in the order
 * of the batch, and a node whose g, operator or budget an earlier node of
 * the batch has changed is generated again, so that the search, its path,
 * z and its counters are those of the search without the Executor,
 * whatever p. The Domain must allow concurrent calls of its expansion (one
 * per worker index), and a pruning that adapts to the states it has seen
 * [see PruningSwitchOff] may decide differently. The Executor belongs to
 * the caller, who can reuse it for any number of searches: no thread is
 * started by a search.
 *
 * The exhaustive termination, the canonical parent of an OrderedDomain, the
 * dominance of a DominatingDomain and the budget of a BudgetDomain are
 * those of AStar [see AStar.h]: with the exhaustive termination, line 3
 * reads "while OPEN has a node of \f$ f \leq L \f$" and line 14 pushes the
 * nodes of \f$ f \leq L \f$, \f$ L = \min\{ U , z \} + \epsilon \f$, so
 * that a node of f equal to L is expanded too; the dominance drops a node
 * at line 4, when it is taken from OPEN. With
 * SearchOptions::goal_at_generation, line 14 also records as the goal each
 * node of \f$ h = 0 \f$ and \f$ f \leq L \f$ that is a goal cheaper
 * than z (of the smaller order among those of the same g, on an
 * OrderedDomain), lowering z and L before the next node is pushed; the
 * nodes are taken in the order of the batch, so that z, the budgets and the
 * counters stay those of the search without the Executor, whatever p.
 *
 * With SearchOptions::bound_mode set to BoundMode::prove and a finite
 * upper bound U [see AStar], line 2 sets \f$ z \gets U' \f$, U' being
 * the least cost cut [see TieGapLimit::cuts()], line 8 drops before line 9
 * a successor of \f$ g' \geq U' \f$ (or \f$ g' + h \geq U' \f$, with
 * the h given by for_each_successor on a Domain that is not a
 * BatchHeuristicDomain), and line 15 returns Status::bound_optimal, with
 * no path and the cost U, if no goal cheaper than U has been found; the
 * weight must be 1.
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

#ifndef __PBeFS_BatchAStar
 #define __PBeFS_BatchAStar
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <cmath>

#include <cstdint>

#include <memory>

#include <stdexcept>

#include <span>

#include <type_traits>

#include <vector>

#include "PBeFS/astar/AStar.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS BatchOptions ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the options of BatchAStar, whose weight \f$ w \f$ of the heuristic is
/// that of SearchOptions (1 if smaller)

//! [bounded-suboptimal-sig-batch]
struct BatchOptions : public SearchOptions {

 /// the nodes expanded at each cycle, 1 if 0
 std::size_t batch = 1;

 };  // end( struct( BatchOptions ) )
//! [bounded-suboptimal-sig-batch]

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
namespace detail {

 /// the OPEN list of BatchAStar for a Domain D that is not an
 /// OrderedDomain
 template< Domain D , bool = OrderedDomain< D > >
 struct BatchOpen {
  using type = default_open_t< D >;
  };

 /// the OPEN list of BatchAStar for an OrderedDomain D
 template< Domain D >
 struct BatchOpen< D , true > {
  using type = OrderedOpenList< Node< state_t< D > , cost_t< D > > ,
                                order_t< D > >;
  };

 }  // end( namespace detail )

/// the OPEN list by default of BatchAStar: that of default_open_t, and on
/// an OrderedDomain the heap whose ties of f and g go to the smaller
/// order() [see OrderedOpenList]

template< Domain D >
using batch_open_t = typename detail::BatchOpen< D >::type;

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS BatchAStar ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the batch weighted A* over a Domain, with the OPEN list Open
/** A node keeps \f$ w h \f$ in its field h, rounded down with integer
 * costs, so that the OPEN list orders by \f$ g + w h \f$; the Solution
 * counts in generated the successors, and the heuristic is computed for
 * stored of them, one per node. On an OrderedDomain the OPEN list by
 * default breaks the ties of f and g by the smaller order() [see
 * batch_open_t]. search(), reset() and set_domain() keep
 * the structures from one search to the next as those of AStar do [see
 * AStar::search()], CLOSED, the pool, OPEN and the buffers of the
 * successors of the workers, and the Executor is the one set. */

template< Domain D , class Open = batch_open_t< D > ,
          ADS::WorkerExecutor Executor = ADS::ThreadPool >
class BatchAStar {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using State = state_t< D >;                       ///< the state type
 using Cost = cost_t< D >;                         ///< the cost type
 using NodeT = Node< State , Cost >;               ///< the node type
 using SolutionT = Solution< State , Cost >;       ///< the solution type

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the Domain (which must outlive the BatchAStar);
 /// throws std::invalid_argument if the options ask for the exhaustive
 /// termination or BoundMode::prove with a weight other than 1 [see
 /// TieGapLimit]

 explicit BatchAStar( const D & domain , const BatchOptions & options = {} )
  : f_domain( & domain ) , f_options( checked( options ) ) {}

 /// copy constructor: the Domain, the options, the Executor and the stop
 /// flag, not the structures kept by search()

 BatchAStar( const BatchAStar & o )
  : f_domain( o.f_domain ) , f_options( o.f_options ) , f_ex( o.f_ex ) ,
    f_stop( o.f_stop ) {}

 /// move constructor, the structures kept by search() included

 BatchAStar( BatchAStar && ) noexcept = default;

/*------------------------- OTHER INITIALIZATIONS --------------------------*/
 /// sets the Executor on which the expansions of a batch run, which must
 /// outlive the searches; nullptr (the default) expands them one after the
 /// other on the calling thread

 void set_executor( Executor * ex ) noexcept { f_ex = ex; }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the flag, nullptr for none, read with the time limit: once
 /// another thread sets it, the search ends with Status::time_limit [see
 /// SearchOptions::time_limit]; the flag must outlive the searches

 void set_stop( const std::atomic< bool > * stop ) noexcept {
  f_stop = stop;
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the Domain of the next searches, which must outlive them; the
 /// structures kept by search() stay [see AStar::set_domain()]

 void set_domain( const D & domain ) noexcept { f_domain = & domain; }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the options of the next searches, checked and completed as the
 /// constructor does, which throws the same std::invalid_argument and
 /// leaves the object as it was; the structures kept by search() stay [see
 /// AStar::set_options()]

 void set_options( const BatchOptions & options ) {
  f_options = checked( options );
  }

/*-------------------------------- SOLVING ---------------------------------*/
 /// searches the Domain, returning the Solution, on structures of its own

 [[nodiscard]] SolutionT solve( void ) const {
  Work wk( first_slots() );
  return( run( wk ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// searches the Domain as solve() does, with the same Solution, on the
 /// structures kept by the object, emptied by reset() at the start of each
 /// call but the first [see AStar::search()]; the Executor is the one set,
 /// and can be the same for any number of searches

 [[nodiscard]] SolutionT search( void ) {
  if( f_work )
   f_work->reset();
  else
   f_work = std::make_unique< Work >( first_slots() );
  return( run( *f_work ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// empties the structures kept by search(), keeping their memory, as
 /// AStar::reset() does; the buffers of the successors of the workers keep
 /// theirs too

 void reset( void ) {
  if( f_work )
   f_work->reset();
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 /// a successor: its state, the cost of its edge, its h, its operator
 struct Kid {
  State s;
  Cost c;
  Cost h;
  std::uint8_t op;
  };

 /// the g, the budget and the operator of a node when its successors were
 /// generated
 struct Snap {
  Cost g{};
  Cost b{};
  std::uint8_t op = no_op;
  };

 /// the structures of a search: the nodes, CLOSED, OPEN and the buffers
 struct Work {
  explicit Work( std::size_t slots )
   : table( slots , pool ) , open( make_open< Open >( pool ) ) {}
  /// all of them emptied, their memory kept [see AStar::reset()]
  void reset( void ) {
   open.clear();
   table.reset();
   pool.clear();
   }
  NodePool< NodeT > pool;                  // the nodes
  NodeTable< NodeT > table;                // CLOSED
  Open open;                               // OPEN
  std::vector< NodeT * > batch , work , fresh , push;
  std::vector< State > states , doms;
  std::vector< Cost > hs;
  std::vector< std::vector< Kid > > kids;  // the successors of work
  std::vector< Snap > snap;                // g and op when generated
  };

 /// the options o with a batch of 1 for 0 and the weight 1 for a smaller
 /// one; throws std::invalid_argument if they ask for the exhaustive
 /// termination or BoundMode::prove with a weight other than 1, or for a
 /// tie gap or a tolerance that TieGapLimit refuses
 [[nodiscard]] static BatchOptions checked( BatchOptions o ) {
  if( o.batch == 0 )
   o.batch = 1;
  if( ! ( o.weight >= 1 ) )
   o.weight = 1;
  if( TieGapLimit< Cost >( o , "BatchAStar" ).on() && ( o.weight != 1 ) )
   throw( std::invalid_argument( "BatchAStar: the exhaustive search takes "
                                 "the weight 1" ) );
  if( ( o.bound_mode == BoundMode::prove ) && ( o.weight != 1 ) )
   throw( std::invalid_argument( "BatchAStar: the prove mode takes the "
                                 "weight 1" ) );
  return( o );
  }

 /// the slots of CLOSED at the start: for the expected nodes, if given
 [[nodiscard]] std::size_t first_slots( void ) const noexcept {
  return( f_options.expected_nodes
          ? NodeTable< NodeT >::slots_for( f_options.expected_nodes )
          : 1024 );
  }

 /// the search on the structures wk, empty
 [[nodiscard]] SolutionT run( Work & wk ) const
 {
  Stopwatch clock;
  detail::SearchBudget limits( f_options , f_stop , clock );
  const D & dom = *f_domain;             // the Domain
  SolutionT sol;
  SearchStats & st = sol.stats;
  NodePool< NodeT > & pool = wk.pool;
  NodeTable< NodeT > & table = wk.table;
  Open & open = wk.open;
  auto & batch = wk.batch;
  auto & work = wk.work;
  auto & fresh = wk.fresh;
  auto & push = wk.push;
  auto & states = wk.states;
  auto & doms = wk.doms;
  auto & hs = wk.hs;
  auto & kids = wk.kids;                 // the successors of work
  auto & snap = wk.snap;                 // g and op when generated

  const State s0 = dom.initial_state();
  NodeT * root = pool.allocate();
  *root = NodeT{ s0 , Cost( 0 ) , inflate( heuristic( s0 , states , hs ) ) ,
                 nullptr , false , false };
  table.find_or_insert( s0 , dom.hash( s0 ) , [ & ] {
   return( root );
   } );
  // a node pushed with f = g + h, and the key order() of its state if Open
  // takes it [see batch_open_t]
  const auto push_node = [ & ]( NodeT * m ) {
   if constexpr( requires { open.push( m , m->g , m->g ,
                                       dom.order( m->state ) ); } )
    open.push( m , m->g , Cost( m->g + m->h ) , dom.order( m->state ) );
   else
    open.push( m );
   };
  push_node( root );

  NodeT * goal = nullptr;
  Cost z = infinite_cost< Cost >();
  TieGapLimit< Cost > lim( f_options , "BatchAStar" );
  const bool exh = lim.on();               // the exhaustive termination
  // the goals tested when generated, with the exhaustive termination
  const bool gen = exh && f_options.goal_at_generation;
  const double tol = f_options.cost_tolerance;  // of the real costs
  const bool prv = lim.proving();          // the cut of BoundMode::prove
  if( prv )
   z = lim.cut_cost();
  // true if the goal n is better than goal, compared by z and not by the
  // g of goal, which a cheaper path to the same goal lowers first
  const auto better_goal = [ & ]( const NodeT * n ) {
   if( ! goal )
    return( true );
   if( exh ? cheaper( n->g , z , tol ) : ( n->g < z ) )
    return( true );
   if constexpr( OrderedDomain< D > )
    return( detail::same_cost( n->g , z , tol ) &&
            ( dom.order( n->state ) < dom.order( goal->state ) ) );
   else
    return( false );
   };
  // the successors of n by the worker wk, in out, with g and op recorded
  const auto generate = [ & ]( NodeT * n , std::size_t wk ,
                               std::vector< Kid > & out , Snap & sn ) {
   out.clear();
   sn = Snap{ n->g , budget( lim , n ) , n->op };
   // the Domain computes the h of the successors from the true one
   const Cost hn = ( f_options.weight == 1 ) || BatchHeuristicDomain< D >
                   ? n->h : Cost( dom.heuristic( n->state ) );
   const auto kid = [ & ]( const State & t , Cost c , Cost ht ,
                           std::uint8_t op ) {
    out.push_back( Kid{ t , c , ht , op } );
    };
   if constexpr( WorkerBudgetDomain< D > || WorkerDomain< D > ||
                 BudgetDomain< D > )
    for_each_child( dom , n->state , hn , n->op , WorkerIndex{ wk } ,
                    SuccessorBudget< Cost >{ sn.b } , kid );
   else {
    static_cast< void >( wk );
    for_each_child( dom , n->state , hn , n->op , kid );
    }
   };
  // the successors of n merged into CLOSED, in their order
  const auto merge = [ & ]( NodeT * n , const std::vector< Kid > & v ) {
   for( const Kid & k : v ) {
    ++st.generated;
    const Cost g = n->g + k.c;
    if( prv && lim.cuts( g , BatchHeuristicDomain< D > ? Cost( 0 ) : k.h ) )
     continue;
    auto [ m , isnew ] = table.find_or_insert( k.s , dom.hash( k.s ) ,
                                               [ & ] {
     NodeT * x = pool.allocate();
     *x = NodeT{ k.s , g , k.h , n , false , false , k.op };
     return( x );
     } );
    push.push_back( m );
    if( isnew ) {
     fresh.push_back( m );
     continue;
     }
    if( ! cheaper( g , m->g , tol ) ) {
     push.pop_back();
     // a path of the same g: the parent of the smaller order, and a
     // closed node is not reopened
     if constexpr( OrderedDomain< D > )
      if( detail::same_cost( g , m->g , tol ) &&
          detail::better_parent( dom , *m ,
                                 dom.order( n->state ) ) ) {
       m->parent = n;
       m->op = k.op;
       }
     ++st.duplicates;
     continue;
     }
    m->g = g;
    m->parent = n;
    m->op = k.op;
    m->closed = false;
    }
   };

  for( ;; ) {
   batch.clear();                                       // line 4
   while( batch.size() < f_options.batch ) {
    while( ! open.empty() && open.top().stale() )
     open.pop();
    if( open.empty() || ( exh ? lim.template beyond< Open >( open.top_f() )
                              : ( open.top_f() >= z ) ) )
     break;
    NodeT * n = open.pop().node;
    if constexpr( DominatingDomain< D > )
     if( detail::dominated( dom , table , n->state , n->g , doms , tol ) ) {
      n->closed = true;  // dropped: closed and not expanded
      ++st.dominated;
      continue;
      }
    n->closed = true;
    batch.push_back( n );
    }
   if( batch.empty() )                                  // line 3
    break;

   // with an Executor, the successors of the nodes of the batch that
   // are not goals are generated at once, by p workers, the caller among
   // them; then, in the order of the batch, the goals are recorded and the
   // successors merged, a node being generated again if its g, its
   // operator or its budget has changed since, so that the search is the
   // one that generates them one after the other, whatever p
   const bool par = f_ex && ( batch.size() > 1 );
   if( par ) {
    work.clear();
    for( NodeT * n : batch )
     if( ! dom.is_goal( n->state ) )
      work.push_back( n );
    if( kids.size() < batch.size() ) {
     kids.resize( batch.size() );
     snap.resize( batch.size() );
     }
    const std::size_t p = std::min( std::size_t( f_ex->concurrency() ) ,
                                    work.size() );
    std::atomic< std::size_t > next{ 0 };
    if( p > 0 )
     f_ex->run( p , [ & ]( std::size_t wk ) {
      for( std::size_t i ; ( i = next.fetch_add( 1 ,
                                  std::memory_order_relaxed ) ) <
                           work.size() ; )
       generate( work[ i ] , wk , kids[ i ] , snap[ i ] );
      } );
    }
   else
    if( kids.empty() ) {
     kids.resize( 1 );
     snap.resize( 1 );
     }

   fresh.clear();                                       // lines 5 to 12
   push.clear();
   std::size_t j = 0;                      // the next node of work
   for( NodeT * n : batch ) {
    ++st.expanded;
    if( n->expanded )
     ++st.reexpanded;
    n->expanded = true;
    if( dom.is_goal( n->state ) ) {
     if( better_goal( n ) ) {
      z = n->g;
      goal = n;
      if( exh )
       lim.set_incumbent( n->g );
      }
     continue;
     }
    if( par ) {
     const Snap & sn = snap[ j ];
     if( ( sn.g != n->g ) || ( sn.op != n->op ) ||
         ( sn.b != budget( lim , n ) ) )
      generate( n , 0 , kids[ j ] , snap[ j ] );
     merge( n , kids[ j++ ] );
     }
    else {
     generate( n , 0 , kids[ 0 ] , snap[ 0 ] );
     merge( n , kids[ 0 ] );
     }
    }

   heuristics( fresh , states , hs );                   // line 13
   for( NodeT * m : push ) {             // line 14, in the order of A*
    // a goal generated within L lowers z, in the order of the batch
    if( gen && ( m->h == Cost( 0 ) ) &&
        ! lim.template beyond< Open >( m->g ) && better_goal( m ) &&
        dom.is_goal( m->state ) ) {
     z = m->g;
     goal = m;
     lim.set_incumbent( m->g );
     ++st.goals_generated;
     }
    if( exh ? ! lim.template beyond< Open >( Cost( m->g + m->h ) )
            : ( m->g + m->h < z ) )
     push_node( m );
    }

   if( limits.exhausted( pool.size() ) ) {
    sol.status = limits.status();
    break;
    }
   }

  if( ( ! detail::at_limit( sol.status ) ) && goal ) {
   if( ( ! exh ) || ( ! lim.bounded() ) ||
       cheaper( double( goal->g ) , lim.upper_bound() , tol ) ) {
    sol.status = Status::solved;
    sol.cost = goal->g;
    if( exh )
     sol.bound = goal->g;
    sol.path = trace_path( goal );
    }
   }
  if( exh && ( ! detail::at_limit( sol.status ) ) &&
      ( sol.status != Status::solved ) && lim.bounded() ) {
   sol.status = Status::bound_held;
   sol.bound = goal ? goal->g : lim.limit_cost();
   }
  if( prv && ( ! goal ) && ( ! detail::at_limit( sol.status ) ) ) {
   sol.status = Status::bound_optimal;
   sol.cost = sol.bound = lim.bound_cost();
   }

  st.stored = pool.size();
  st.expanded_by = { st.expanded };
  st.stored_by = { st.stored };
  st.seconds = clock.seconds();
  return( sol );
  }

 /// the budget of the expansion of n, if D takes one [see BudgetDomain]
 [[nodiscard]] static Cost budget( const TieGapLimit< Cost > & lim ,
                                   const NodeT * n ) noexcept {
  if constexpr( WorkerBudgetDomain< D > || BudgetDomain< D > )
   return( lim.budget( n->g ).value );
  else {
   static_cast< void >( lim );
   static_cast< void >( n );
   return( Cost( 0 ) );
   }
  }

 /// \f$ w h \f$, rounded down with integer costs
 [[nodiscard]] Cost inflate( Cost h ) const {
  if( f_options.weight == 1 )
   return( h );
  if constexpr( std::is_integral_v< Cost > )
   return( Cost( std::floor( f_options.weight * double( h ) ) ) );
  else
   return( Cost( f_options.weight * h ) );
  }

 /// the heuristic of s, through heuristic_batch() if there is one
 Cost heuristic( const State & s , std::vector< State > & states ,
                 std::vector< Cost > & hs ) const {
  if constexpr( BatchHeuristicDomain< D > ) {
   states.assign( 1 , s );
   hs.assign( 1 , Cost( 0 ) );
   f_domain->heuristic_batch( std::span< const State >( states ) ,
                             std::span< Cost >( hs ) );
   return( hs[ 0 ] );
   }
  else
   return( Cost( f_domain->heuristic( s ) ) );
  }

 /// the field h of the nodes of v, \f$ w h \f$, computed in one batch for
 /// a BatchHeuristicDomain, from the h given with the successors otherwise
 void heuristics( const std::vector< NodeT * > & v ,
                  std::vector< State > & states ,
                  std::vector< Cost > & hs ) const {
  if constexpr( BatchHeuristicDomain< D > ) {
   if( v.empty() )
    return;
   states.clear();
   for( const NodeT * m : v )
    states.push_back( m->state );
   hs.assign( v.size() , Cost( 0 ) );
   f_domain->heuristic_batch( std::span< const State >( states ) ,
                             std::span< Cost >( hs ) );
   for( std::size_t i = 0 ; i < v.size() ; ++i )
    v[ i ]->h = inflate( hs[ i ] );
   }
  else
   for( NodeT * m : v )
    m->h = inflate( m->h );
  }

 const D * f_domain;                                 ///< the Domain
 BatchOptions f_options;                             ///< the options
 Executor * f_ex = nullptr;                          ///< given, or nullptr
 std::unique_ptr< Work > f_work;          ///< the structures of search()
 const std::atomic< bool > * f_stop = nullptr;       ///< the stop, if any

 };  // end( class( BatchAStar ) )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// searches a Domain with the batch weighted A*

template< Domain D , ADS::WorkerExecutor Executor = ADS::ThreadPool >
[[nodiscard]] Solution< state_t< D > , cost_t< D > > batch_astar(
 const D & domain , const BatchOptions & options = {} ,
 Executor * ex = nullptr )
{
 BatchAStar< D , batch_open_t< D > , Executor > b( domain , options );
 b.set_executor( ex );
 return( b.solve() );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_BatchAStar */

/*--------------------------------------------------------------------------*/
/*------------------------- End File BatchAStar.h --------------------------*/
/*--------------------------------------------------------------------------*/
