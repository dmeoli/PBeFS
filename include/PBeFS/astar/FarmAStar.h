/*--------------------------------------------------------------------------*/
/*---------------------------- File FarmAStar.h ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template FarmAStar, a centralized parallel A*
 * written as a farm with feedback on an executor of ADS: a master holds OPEN
 * and CLOSED, and the workers expand the nodes it sends them.
 *
 * The search is the centralized scheme of section 3.2 of Fukunaga et al.
 * (2017), written as a farm with feedback, with the notation of the page
 * "Best-first search and A*" of the documentation: the master alone holds
 * OPEN, CLOSED, the nodes and the incumbent \f$ z \f$, out counts the tasks
 * at the workers, and INSERT is the one of HDA* [see HDAStar.h] on the lists
 * of the master:
 *
 * \code{.unparsed}
 *  1  procedure MASTER(s₀, p)
 *  2     z ← ∞;  out ← 0;  INSERT(s₀, 0, nil)
 *  3     loop
 *  4        DISPATCH()
 *  5        if out = 0 and OPEN has no node of f < z then return
 *  6        receive a task T back from a worker;  out ← out − 1
 *  7        for each successor v of a node u of T, with c(u, v) and h(v) do
 *  8           if g(u) + c(u, v) + h(v) < z then INSERT(v, g(u) + c(u, v), u)
 *  9  procedure DISPATCH()
 * 10     while out < p and OPEN has a node of f < z do
 * 11        T ← ∅
 * 12        while |T| < batch and OPEN has a node of f < z do
 * 13           u ← the first node of OPEN, removed;  close u
 * 14           if u is a goal then z ← min(z, g(u)), recording u if g(u) < z
 * 15           else T ← T ∪ {u}
 * 16        if T = ∅ then return
 * 17        send T to a free worker;  out ← out + 1
 * 18  procedure WORKER(T)                       ▷ on each of the p workers
 * 19     for each u ∈ T, add to T the successors v of u, with c(u, v), h(v)
 * 20     send T back to the master
 * \endcode
 *
 * The test of line 5 is exact, since the master alone changes OPEN and
 * \f$ z \f$ and a node is either in OPEN or in a task that is out; the
 * workers only generate the successors, and therefore the scheme pays when
 * the generation costs much more than the bookkeeping of line 8, which the
 * master does alone. The weight, the duplicate dropping and the anytime
 * search change the tests of lines 5, 8, 10 and 12 and the reopening of
 * INSERT as in HDAStar [see HDAStar.h and Weight.h]. A node of a task
 * that is out may be reopened at line 8 by a cheaper path; DISPATCH then
 * puts it aside, without sending it, until its task comes back, so that
 * no state is expanded by two workers at once [see WorkerDomain].
 *
 * With SearchOptions::tie_gap_abs, tie_gap_rel or upper_bound off their
 * defaults the termination is exhaustive, as in AStar [see TieGapLimit]:
 * with \f$ L = \min\{ U , z \} + \epsilon \f$, kept by the master, lines
 * 5, 8, 10 and 12 test \f$ f \leq L \f$ instead of \f$ f < z \f$, a goal
 * selected at line 14 lowers \f$ z \f$ (among the goals of the same g, the
 * one of the smaller order on an OrderedDomain), and the search returns
 * the best goal if it is cheaper than U, ending otherwise with
 * Status::bound_held; the test of line 5 stays exact. On an OrderedDomain,
 * INSERT keeps as the parent of a node reached again with the same g the
 * one of the smaller order, as AStar does. A worker passes to a
 * WorkerDomain its index in \f$ [ 0 , p ) \f$, and to a BudgetDomain the
 * budget \f$ L - g( u ) \f$ of the L of the master when it sent u,
 * infinite unless the search is exhaustive. With
 * SearchOptions::goal_at_generation the exhaustive search shares
 * \f$ z \f$ with the workers, as an atomic value that a compare and swap
 * never raises: a worker that generates at line 19 a goal v of
 * \f$ h( v ) = 0 \f$ and f not above its L lowers \f$ z \f$, and takes
 * the budget of each node of its task down to that of the L of the z it
 * reads, and the master computes L again from \f$ z \f$ at each task back;
 * the goal is recorded when the master selects it, as without the option.
 * By the rounds of KBFS the workers keep the budgets sent, and the master
 * tests the goals at line 8, in the order of the tasks, so that each round
 * is the same search at every run. The test of line 5 stays exact, since
 * with no task out no worker changes \f$ z \f$.
 *
 * With SearchOptions::bound_mode set to BoundMode::prove and a finite
 * upper bound U [see AStar], the incumbent of the master starts at U', the
 * least cost cut [see TieGapLimit::cuts()], so that lines 5, 8, 10 and 12
 * prune every node of \f$ f \geq U' \f$, a BudgetDomain gets the budget
 * \f$ U - g( u ) \f$, and the search ends with Status::bound_optimal, no
 * path and the cost U if no goal cheaper than U is selected; the weight
 * must be 1.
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

#ifndef __PBeFS_FarmAStar
 #define __PBeFS_FarmAStar
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <memory>

#include <stdexcept>

#include <tuple>

#include <type_traits>

#include <unordered_set>

#include <vector>

#include "ADS/Portable.h"

#include "PBeFS/astar/HDAStar.h"

#include "ADS/parallel/Farm.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS FarmOptions ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the options of FarmAStar: those of the parallel searches, and the
/// rounds of KBFS

//! [more-parallel-schemes-sig-farm-options]
struct FarmOptions : public ParallelOptions {

 /// true for the synchronous rounds of KBFS: the master sends a task to
 /// each worker, waits for all of them and inserts their successors in the
 /// order in which it sent them before the next round
 bool synchronous = false;

 FarmOptions( void ) = default;

 /// the options of the parallel searches, without rounds
 FarmOptions( const ParallelOptions & o ) : ParallelOptions( o ) {}

 };  // end( struct( FarmOptions ) )
//! [more-parallel-schemes-sig-farm-options]

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS FarmAStar -----------------------------*/
/*--------------------------------------------------------------------------*/
/// a master-worker parallel A* on a farm with feedback
/** The master of the farm alone owns OPEN, CLOSED and
 * the nodes, so it needs no lock. It sends the best nodes of OPEN, batch at
 * a time, to the workers that are free (the farm schedules on demand); a
 * worker generates the successors of its nodes with their costs and
 * heuristic values and sends them back on the feedback channel, and the
 * master checks them against CLOSED and puts the new and improved ones in
 * OPEN. It is the centralized approach of Kumar, Ramesh and Rao (1988), the
 * same as SPAStar but with the master in place of the locks, close to the
 * K-best-first search of Felner, Kraus and Korf (2003) without its
 * synchronization at each round. A node may be expanded before its g is
 * optimal, and then re-expanded; the incumbent prunes, and the search ends
 * when no node of OPEN has f below the incumbent and no node is out at a
 * worker. Since the master does all the bookkeeping, FarmAStar pays only
 * when the expansions are slow.
 *
 * With the option synchronous, the farm is the K-best-first search of
 * Felner, Kraus and Korf (2003) with \f$ K \f$ the workers times batch:
 * the master sends a task to each worker, waits until all of them are
 * back, and only then inserts their successors, task after task in the
 * order in which it sent them, and sends the next round; the order of the
 * expansions is then that of a sequential search, the same at each run.
 *
 * The farm runs threads + 1 threads, those of an Executor of ADS [see
 * ADS::feedbackFarm()]: with PBEFS_PIN the master takes the first CPU of the
 * affinity mask and the worker \f$ i \f$ the CPU \f$ i + 1 \f$ of it,
 * counting from 0 [see pin_worker()], but for the thread of the caller.
 * Since the master and the workers wait for each other, they must all run
 * at once, and ADS::TBBExecutor, which does not promise it, is refused at
 * compile time [see ConcurrentExecutor].
 *
 * Observer is called at the events of the search [see SearchObserver.h],
 * all by the master, whose index is 0, that of the worker \f$ i \f$ of
 * the farm being \f$ i + 1 \f$: the master expands (it closes the nodes
 * that it sends), and the successors that come back from the worker
 * \f$ i \f$ are a message from \f$ i + 1 \f$ to 0 and are generated by
 * \f$ i + 1 \f$. */

template< Domain D , ConcurrentExecutor Executor = ADS::ThreadPool ,
          class Open = std::conditional_t<
           std::is_integral_v< cost_t< D > > ,
           BucketOpenList< Node< state_t< D > , cost_t< D > > > ,
           HeapOpenList< Node< state_t< D > , cost_t< D > > > > ,
          class Observer = NullObserver >
class FarmAStar {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using State = state_t< D >;                       ///< the state type
 using Cost = cost_t< D >;                         ///< the cost type
 using NodeT = Node< State , Cost >;               ///< the node type
 using SolutionT = Solution< State , Cost >;       ///< the solution type

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the Domain (which must outlive the FarmAStar);
 /// threads is the number of workers, batch the nodes per task; throws
 /// std::invalid_argument if the options ask for the exhaustive
 /// termination or BoundMode::prove with a weight other than 1 [see
 /// TieGapLimit]

 explicit FarmAStar( const D & domain , const FarmOptions & options = {} )
  : f_domain( domain ) , f_options( options ) , f_w( domain , options ) ,
    f_lim( options , "FarmAStar" ) {
  f_options.normalize();
  if( f_lim.on() && ! f_w.unit() )
   throw( std::invalid_argument( "FarmAStar: the exhaustive search takes "
                                 "the weight 1" ) );
  if( ( options.bound_mode == BoundMode::prove ) && ! f_w.unit() )
   throw( std::invalid_argument( "FarmAStar: the prove mode takes the "
                                 "weight 1" ) );
  }

/*------------------------- OTHER INITIALIZATIONS --------------------------*/
 /// sets the Executor that runs the master and the workers, which must
 /// outlive the searches and have at least threads + 1 threads; without
 /// it, each search builds one of threads + 1 threads

 void set_executor( Executor & ex ) noexcept { f_ex = &ex; }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the observer of the searches, which must outlive them

 void set_observer( Observer & o ) noexcept { f_obs.set( o ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the flag, nullptr for none, read with the time limit: once
 /// another thread sets it, the search ends with Status::time_limit [see
 /// SearchOptions::time_limit]; the flag must outlive the searches

 void set_stop( const std::atomic< bool > * stop ) noexcept {
  f_stop = stop;
  }

/*-------------------------------- SOLVING ---------------------------------*/
 /// searches the Domain, returning the Solution

 [[nodiscard]] SolutionT solve( void ) const
 {
  Stopwatch clock;
  const unsigned w = f_options.threads;
  Observer & obs = f_obs.get( "FarmAStar" );
  obs.on_start( w + 1 );
  Master master( *this , obs );
  std::vector< char > pinned( w , 0 );
  const auto start = [ & ]( auto && emit , std::size_t ) {
   if( ! ADS::isRunCaller() )
    pin_worker( 0 );
   master.start( emit );
   };
  const auto back = [ & ]( Task * t , auto && emit ) {
   return( master.back( t , emit ) );
   };
  const auto work = [ & ]( Task * t , std::size_t i ) {
   if( ! pinned[ i ] ) {                   // each index on one thread
    pinned[ i ] = 1;
    if( ! ADS::isRunCaller() )
     pin_worker( unsigned( i + 1 ) );
    }
   if constexpr( observes< Observer > )
    t->worker = unsigned( i + 1 );
   expand( t , i , master.f_z );
   return( t );
   };
  if( f_ex )
   ADS::feedbackFarm< Task * , Task * >( *f_ex , w , start , back , work );
  else {
   Executor ex( w + 1 );
   ADS::feedbackFarm< Task * , Task * >( ex , w , start , back , work );
   }

  SolutionT sol;
  sol.stats = master.f_st;
  sol.stats.stored = master.f_pool.size();
  sol.stats.one_worker();
  sol.improvements = std::move( master.v_impr );
  if( f_lim.on() )
   detail::finish_exhaustive( sol , master.f_goal , master.f_limit_hit ,
                              f_lim , f_domain , []( const NodeT * n ) {
                               return( trace_path( n ) );
                               } );
  else
   finish_solution( sol , master.f_goal , master.f_limit_hit ,
                    master.f_h0 , f_w , f_domain );
  if( sol.status == Status::node_limit )   // or the time, or the flag
   sol.status = master.f_budget.status();
  if( f_lim.proving() && ( sol.status == Status::unsolvable ) ) {
   sol.status = Status::bound_optimal;
   sol.cost = sol.bound = f_lim.bound_cost();
   }
  sol.stats.seconds = clock.seconds();
  obs.on_finish();
  return( sol );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 // a task: nodes to expand, and then their successors
 struct Task {
  std::vector< NodeT * > nodes;                           // the nodes
  std::vector< std::uint8_t > ops;          // their operators, when sent
  std::vector< Cost > gs;                   // their g, when sent
  std::vector< SuccessorBudget< Cost > > budgets;  // their budgets
  std::vector< std::tuple< std::size_t , State , Cost , Cost ,
                           std::uint8_t > > succ;
          // per successor: its node, state, edge cost, h and operator
  std::uint64_t goals = 0;                  // the goals that lowered z
  // the worker of the farm that expanded it, + 1, if observed
  ADS_NO_UNIQUE_ADDRESS std::conditional_t< observes< Observer > , unsigned ,
                                            NullObserver > worker{};
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the master: OPEN, CLOSED, the nodes and the counters

 struct Master {

  Master( const FarmAStar & a , Observer & o ) : f_a( a ) , f_obs( o ) {}

  Master( const Master & ) = delete;
  Master & operator=( const Master & ) = delete;

  // the start: the root, and the first tasks
  template< class E >
  void start( E && emit ) {
   const State s0 = f_a.f_domain.initial_state();
   f_h0 = Cost( f_a.f_domain.heuristic( s0 ) );
   insert( s0 , Cost( 0 ) , f_h0 , nullptr , no_op ,
           f_a.f_domain.hash( s0 ) );
   dispatch( emit );
   }

  // a task back, with the successors of its nodes; false once nothing is
  // out at the workers and nothing is left to send
  template< class E >
  bool back( Task * t , E && emit ) {
   --f_out;
   if( f_gen )                           // z lowered by the workers
    refresh();
   if( f_a.f_options.synchronous ) {     // the round, once all are back
    if( f_out > 0 )
     return( true );
    for( Task * r : v_round )
     insert_all( r );
    v_round.clear();
    }
   else
    insert_all( t );
   if( f_track )
    release( t );
   if( f_budget.exhausted( f_pool.size() ) )
    f_limit_hit = true;
   dispatch( emit );
   return( ( f_out > 0 ) || ( ! f_limit_hit && has_work() ) );
   }

  // the successors of the nodes of t inserted, and t free again
  void insert_all( Task * t ) {
   if constexpr( observes< Observer > )
    f_obs.on_message( t->worker , 0 , t->succ.size() );
   f_st.goals_generated += t->goals;
   v_hash.resize( t->succ.size() );       // prefetch the batch first
   for( std::size_t i = 0 ; i < t->succ.size() ; ++i ) {
    v_hash[ i ] = f_a.f_domain.hash( std::get< 1 >( t->succ[ i ] ) );
    f_table.prefetch( v_hash[ i ] );
    }
   for( std::size_t i = 0 ; i < t->succ.size() ; ++i ) {
    const auto & [ k , s , c , h , o ] = t->succ[ i ];
    ++f_st.generated;
    NodeT * parent = t->nodes[ k ];
    const Cost g = parent->g + c;
    if constexpr( observes< Observer > )
     f_obs.on_generate( t->worker , s , & parent->state , g , h );
    if( cut( g , h ) )
     continue;
    // the rounds of KBFS test the goals here, in the order of the tasks,
    // so that each round is the same at every run
    if( f_gen && f_a.f_options.synchronous && ( h == Cost( 0 ) ) &&
        f_a.f_domain.is_goal( s ) && f_a.lower( f_z , g ) ) {
     ++f_st.goals_generated;
     refresh();
     }
    insert( s , g , h , parent , o , v_hash[ i ] );
    }
   v_free.push_back( t );
   }

  // sends tasks while there are nodes and free workers
  template< class E >
  void dispatch( E && emit ) {
   while( ! f_limit_hit && ( f_out < f_a.f_options.threads ) ) {
    Task * t = nullptr;
    while( NodeT * n = next() ) {
     n->closed = true;
     ++f_st.expanded;
     if( n->expanded )
      ++f_st.reexpanded;
     n->expanded = true;
     if constexpr( observes< Observer > )
      f_obs.on_expand( 0u , n->state , n->g , n->h ,
                       f_a.f_w.key( n->g , n->h ) );
     if( f_a.f_domain.is_goal( n->state ) ) {
      if( ( n->g < f_incumbent ) || ( f_exh && tie_goal( n ) ) ) {
       f_obs.on_solution( 0u , n->g );
       f_incumbent = n->g;
       f_goal = n;
       if( f_gen ) {
        f_a.lower( f_z , n->g );
        refresh();
        }
       else
        if( f_exh )
         f_lim.set_incumbent( n->g );
       if( f_a.f_w.anytime() )
        v_impr.push_back( { n->g , f_h0 , f_st.expanded ,
                            f_clock.seconds() } );
       }
      continue;
      }
     if( ! t ) {
      if( v_free.empty() ) {
       v_tasks.push_back( std::make_unique< Task >() );
       t = v_tasks.back().get();
       }
      else {
       t = v_free.back();
       v_free.pop_back();
       }
      t->nodes.clear();
      t->ops.clear();
      t->gs.clear();
      t->budgets.clear();
      t->succ.clear();
      t->goals = 0;
      }
     t->nodes.push_back( n );
     if( f_track )
      f_flight.insert( n );
     t->ops.push_back( n->op );
     t->gs.push_back( n->g );
     t->budgets.push_back( f_lim.budget( n->g ) );
     if( t->nodes.size() >= f_a.f_options.batch )
      break;
     }
    if( ! t )
     return;
    ++f_out;
    if( f_a.f_options.synchronous )
     v_round.push_back( t );
    emit( t );
    }
   }

  // true if OPEN has a node with f' below the incumbent (any node, if
  // anytime) that the incumbent does not prune
  bool has_work( void ) {
   for( ; ; ) {
    while( ! f_open.empty() && f_open.top().stale() ) {
     f_open.pop();
     f_obs.on_open_pop( 0u , f_open.size() );
     }
    if( f_open.empty() ||
        ( f_exh ? f_lim.template beyond< Open >( f_open.top_f() )
                : ! f_a.f_w.live( f_open.top_f() , f_incumbent ) ) )
     return( false );
    if( f_exh )
     return( true );
    const OpenEntry< NodeT > e = f_open.top();
    if( ! f_a.f_w.prunes( e.g , e.node->h , f_incumbent ) )
     return( true );
    f_open.pop();
    f_obs.on_open_pop( 0u , f_open.size() );
    }
   }

  // the best node of OPEN that has_work() finds, removed, or nullptr; a
  // node whose expansion is still out at a worker (reopened by a cheaper
  // path meanwhile) is put aside until its task comes back
  NodeT * next( void ) {
   while( has_work() ) {
    NodeT * n = f_open.pop().node;
    f_obs.on_open_pop( 0u , f_open.size() );
    if( f_track && n->expanded && f_flight.contains( n ) ) {
     v_deferred.push_back( n );
     continue;
     }
    return( n );
    }
   return( nullptr );
   }

  // the nodes of t no longer out, and the nodes put aside for them back
  // in OPEN, unless closed since
  void release( const Task * t ) {
   for( const NodeT * n : t->nodes )
    f_flight.erase( n );
   std::size_t k = 0;
   for( NodeT * n : v_deferred )
    if( f_flight.contains( n ) )
     v_deferred[ k++ ] = n;
    else
     if( ! n->closed ) {
      f_open.push( n , n->g , f_a.f_w.key( n->g , n->h ) );
      f_obs.on_open_push( 0u , f_open.size() );
      }
   v_deferred.resize( k );
   }

  // the path to s, whose hash is hash, of cost g through parent and op
  void insert( const State & s , Cost g , Cost h , NodeT * parent ,
               std::uint8_t op , std::uint64_t hash ) {
   auto [ x , fresh ] = f_table.find_or_insert( s , hash , [ & ] {
    NodeT * y = f_pool.allocate();
    *y = NodeT{ s , g , h , parent , false , false , op };
    return( y );
    } );
   const Weight< Cost > & w = f_a.f_w;
   if( fresh ) {
    f_open.push( x , g , w.key( g , h ) );
    f_obs.on_open_push( 0u , f_open.size() );
    }
   else
    if( w.improves( x->g , g , x->closed ,
                    [ & ] { return( parent->h ); } , h ) ) {
     x->g = g;
     x->parent = parent;
     x->op = op;
     x->closed = false;
     f_open.push( x , g , w.key( g , h ) );
     f_obs.on_open_push( 0u , f_open.size() );
     }
    else {
     // a path of the same g: the parent of the smaller order, and a
     // closed node is not reopened
     if constexpr( OrderedDomain< D > )
      if( detail::same_cost( g , x->g , w.tolerance() ) &&
          detail::better_parent( f_a.f_domain , *x ,
                                 f_a.f_domain.order( parent->state ) ) ) {
       x->parent = parent;
       x->op = op;
       }
     ++f_st.duplicates;
     f_obs.on_duplicate( 0u , s , g );
     }
   }

  // true if a successor of cost g and heuristic h is pruned: f > L if the
  // search is exhaustive, by the incumbent and the weight otherwise
  bool cut( Cost g , Cost h ) const {
   if( f_exh )
    return( f_lim.template beyond< Open >( f_a.f_w.key( g , h ) ) );
   return( f_a.f_w.prunes( g , h , f_incumbent ) );
   }

  // L computed again from z, which the workers may have lowered
  void refresh( void ) {
   const Cost z = f_z.load( std::memory_order_relaxed );
   if( z != f_seen ) {
    f_seen = z;
    f_lim.set_incumbent( z );
    }
   }

  // true if the goal n, of the cost of the incumbent, is of a smaller order
  // than the goal recorded, on an OrderedDomain
  bool tie_goal( const NodeT * n ) const {
   if constexpr( OrderedDomain< D > )
    return( f_goal &&
            detail::same_cost( n->g , f_incumbent , f_a.f_w.tolerance() ) &&
            ( f_a.f_domain.order( n->state ) <
              f_a.f_domain.order( f_goal->state ) ) );
   else {
    static_cast< void >( n );
    return( false );
    }
   }

  const FarmAStar & f_a;                        // the search
  NodePool< NodeT > f_pool;                     // the nodes
  // CLOSED, sized for the expected nodes, if any
  NodeTable< NodeT > f_table{
   f_a.f_options.expected_nodes
   ? NodeTable< NodeT >::slots_for( f_a.f_options.expected_nodes )
   : 1024 };
  Open f_open;                                  // OPEN
  std::vector< std::unique_ptr< Task > > v_tasks;  // all the tasks
  std::vector< Task * > v_free;                 // tasks to reuse
  std::vector< Task * > v_round;                // the round, in order
  std::vector< std::uint64_t > v_hash;          // hashes of a task back
  // the nodes out at the workers, tracked with more workers and no rounds,
  // and the nodes reopened meanwhile, put aside
  bool f_track = ( f_a.f_options.threads > 1 ) && ! f_a.f_options.synchronous;
  std::unordered_set< const NodeT * > f_flight;
  std::vector< NodeT * > v_deferred;
  unsigned f_out = 0;                           // tasks at the workers
  // the best cost found, U' at the start with BoundMode::prove
  Cost f_incumbent = f_a.f_lim.proving() ? f_a.f_lim.cut_cost()
                                         : infinite_cost< Cost >();
  NodeT * f_goal = nullptr;                     // the best goal found
  bool f_limit_hit = false;                     // a limit is hit
  bool f_exh = f_a.f_lim.on();                  // the search is exhaustive
  // the goals tested when generated, with the exhaustive termination
  bool f_gen = f_exh && f_a.f_options.goal_at_generation;
  TieGapLimit< Cost > f_lim{ f_a.f_lim };       // its L
  // z, shared with the workers if they test the goals when generated
  std::atomic< Cost > f_z{ infinite_cost< Cost >() };
  Cost f_seen = infinite_cost< Cost >();        // the z of f_lim
  SearchStats f_st;                             // the counters
  Stopwatch f_clock;                            // started at the start
  detail::SearchBudget f_budget{ f_a.f_options , f_a.f_stop ,
                                 f_clock };     // the limits
  Cost f_h0{};                                  // the h of the root
  // the incumbents of an anytime search
  std::vector< typename SolutionT::Improvement > v_impr;
  ADS_NO_UNIQUE_ADDRESS observer_ref< Observer > f_obs;  // the observer
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // z lowered to g if g is cheaper, by a compare and swap that never raises
 // it; true if lowered

 bool lower( std::atomic< Cost > & z , Cost g ) const {
  Cost x = z.load( std::memory_order_relaxed );
  while( cheaper( g , x , f_w.tolerance() ) )
   if( z.compare_exchange_weak( x , g , std::memory_order_relaxed ) )
    return( true );
  return( false );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the work of the worker i: the successors of the nodes of a task; with
 // the goals tested when generated and no rounds, a goal of h = 0 within
 // L lowers z, and each budget is taken down to that of the L of z

 void expand( Task * t , std::size_t i , std::atomic< Cost > & z ) const {
  const bool gen = f_lim.on() && f_options.goal_at_generation &&
                   ! f_options.synchronous;
  TieGapLimit< Cost > lim( f_lim );       // L of the z read by the worker
  Cost seen = infinite_cost< Cost >();
  const auto refresh = [ & ]( void ) {
   const Cost x = z.load( std::memory_order_relaxed );
   if( x != seen ) {
    seen = x;
    lim.set_incumbent( x );
    }
   };
  for( std::size_t k = 0 ; k < t->nodes.size() ; ++k ) {
   const NodeT * n = t->nodes[ k ];
   SuccessorBudget< Cost > b = t->budgets[ k ];
   if( gen ) {
    refresh();
    b.value = std::min( b.value , lim.budget( t->gs[ k ] ).value );
    }
   for_each_child( f_domain , n->state , n->h , t->ops[ k ] ,
                   WorkerIndex{ i } , b ,
                   [ & ]( const State & s , Cost c , Cost h ,
                          std::uint8_t o ) {
    t->succ.emplace_back( k , s , c , h , o );
    if( gen && ( h == Cost( 0 ) ) ) {
     const Cost g = t->gs[ k ] + c;
     if( ( ! lim.template beyond< Open >( g ) ) && f_domain.is_goal( s ) &&
         lower( z , g ) ) {
      ++t->goals;
      refresh();
      }
     }
    } );
   }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const D & f_domain;                                   ///< the Domain
 FarmOptions f_options;                                ///< the options
 Weight< Cost > f_w;                                   ///< the weight
 TieGapLimit< Cost > f_lim;            ///< L of the exhaustive termination
 Executor * f_ex = nullptr;                            ///< given, or nullptr
 ADS_NO_UNIQUE_ADDRESS ObserverSlot< Observer > f_obs;  ///< the observer
 const std::atomic< bool > * f_stop = nullptr;         ///< the stop, if any

 };  // end( class( FarmAStar ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_FarmAStar */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File FarmAStar.h --------------------------*/
/*--------------------------------------------------------------------------*/
