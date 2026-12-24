/*--------------------------------------------------------------------------*/
/*----------------------------- File HDAStar.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template HDAStar, Hash Distributed A* on a
 * shared-memory machine, whose workers run on an executor of ADS and
 * exchange nodes through the mailbox of ADS on its channels.
 *
 * The search follows section 3 of Kishimoto, Fukunaga and Botea (AIJ 2013)
 * and section 4.1 of Fukunaga et al. (2017), with the notation of the page
 * "Best-first search and A*" of the documentation; the worker \f$ i \f$ owns
 * the states \f$ v \f$ with \f$ \mathrm{owner}( v ) = i \f$, which only it
 * stores, in its lists \f$ \mathrm{OPEN}_i \f$ and
 * \f$ \mathrm{CLOSED}_i \f$, the incumbent \f$ z \f$ is atomic, and a
 * message \f$ ( v , g' , u ) \f$ carries a state with the cost and the
 * predecessor of the path that reached it:
 *
 * \code{.unparsed}
 *  1  procedure HDA*(s₀, p, owner)
 *  2     z ← ∞;  INSERT(s₀, 0, nil) on owner(s₀)
 *  3     in parallel, on each worker i = 0, ..., p − 1 do
 *  4        while the search is not over do
 *  5           for each message (v, g', u) received do INSERT(v, g', u)
 *  6           if OPEN_i has a node of f < z then
 *  7              u ← the first node of OPEN_i, removed (stale entries
 *                     dropped);  close u
 *  8              if u is a goal then
 *  9                 z ← min(z, g(u)), recording u if g(u) < z
 * 10              else for each successor v of u do
 * 11                 g' ← g(u) + c(u, v)
 * 12                 if g' + h(v) ≥ z then continue
 * 13                 if owner(v) = i then INSERT(v, g', u)
 * 14                 else send (v, g', u) to owner(v)
 * 15              every k expansions, send the outboxes not yet full
 * 16           else
 * 17              send all the outboxes;  wait for mail or for the end
 * 18     return the path to the goal of cost z, if z < ∞
 * 19  procedure INSERT(v, g', u)                       ▷ on the owner i of v
 * 20     if g' + h(v) ≥ z then return
 * 21     if v ∉ CLOSED_i then
 * 22        add v to CLOSED_i, with g(v) ← g' and parent(v) ← u
 * 23     else if g' < g(v) then
 * 24        g(v) ← g';  parent(v) ← u;  v is not closed
 * 25     else return                                         ▷ a duplicate
 * 26     push (g' + h(v), g', v) in OPEN_i
 * \endcode
 *
 * The messages travel in batches of batch nodes, and an outbox is sent when
 * it is full (line 14), every flush_period expansions (line 15) and before the
 * worker waits (line 17); the wait ends when mail arrives or when the
 * mailbox detects the end, i.e., when no worker has a node of
 * \f$ f < z \f$ and no message is in transit, which is the condition of
 * the page "Parallel A*" for an optimal \f$ z \f$. The parents
 * cross the workers, and the path is followed only after all the workers
 * have finished. A worker is written as a loop of turns, each an
 * iteration of the loop of line 4, so that on an InterleavedExecutor the
 * workers take turns on the calling thread, the same at every run [see
 * run_turns()]; there a worker held by its outboxes, or with nothing to
 * expand, ends its turn instead of waiting, and the yields to a worker
 * without a core are skipped.
 *
 * The channels of the mailbox may be bounded (the mesh of ADS is), and
 * while a receiver does not run (more workers than cores) its channel
 * fills: the rest of a batch stays in the outbox, and a sender that went
 * on expanding would pile up there all the nodes it generates for that
 * receiver, behind those refused, expanding ever farther above the
 * optimum. A worker whose outboxes hold more messages than a push never
 * refused leaves there flushes them and, if something is still left,
 * expands nothing and polls again until the receivers have drained their
 * channels [see OutboxHold]. A worker that has sent a node of key smaller
 * than that of its next one pushes its outboxes at once and yields the
 * processor, up to 64 times, until the receiver has turned its loop, since
 * meanwhile it would only expand worse nodes; and every flush_period
 * expansions it yields the processor in the same way while a worker whose
 * published f is smaller than its own has not turned its loop since the
 * previous check, i.e., is waiting for a core. All this changes only the
 * order of the expansions, on which neither the optimality of \f$ z \f$
 * nor the end of the search depends, and a held or yielding worker still
 * polls or returns to its loop, so that no worker waits for another.
 *
 * With a weight \f$ w > 1 \f$ [see SearchOptions and Weight.h] OPEN is
 * ordered by \f$ f' = g + w h \f$, the test of line 6 asks for a node of
 * \f$ f' < z \f$, and lines 12 and 20 prune the nodes of \f$ w f \geq z \f$
 * (\f$ f' \geq z \f$ with duplicate dropping, whose test replaces that of
 * line 23): the search ends with \f$ z \leq w C^* \f$, whatever the order
 * in which the workers expand. The anytime search (anytime weighted HDA*)
 * tests at line 6 that OPEN is not empty, drops at line 7 the nodes of
 * \f$ f \geq z \f$, and prunes those of \f$ f \geq z \f$ at lines 12 and
 * 20, so that it ends with an optimal \f$ z \f$ after recording the
 * incumbents found on the way.
 *
 * With SearchOptions::tie_gap_abs, tie_gap_rel or upper_bound off their
 * defaults the termination is exhaustive, as in AStar [see TieGapLimit]:
 * with \f$ L = \min\{ U , z \} + \epsilon \f$, computed again by each
 * worker from the value of \f$ z \f$ it reads, lines 6, 12 and 20 test
 * \f$ f \leq L \f$ instead of \f$ f < z \f$, a goal selected at line 8
 * lowers \f$ z \f$ (among the goals of the same g, the one of the smaller
 * order on an OrderedDomain) and is not expanded, and the search returns
 * the best goal if it is cheaper than U, ending otherwise with
 * Status::bound_held. Since L only decreases, a worker that reads an old
 * \f$ z \f$ keeps or expands more nodes, never fewer, and when the mailbox
 * detects the end no node of \f$ f \leq L \f$, L being taken at the end,
 * is in OPEN of a worker or in transit. A BudgetDomain gets the budget
 * \f$ L - g( u ) \f$ of the L of the worker, infinite unless the search is
 * exhaustive. With SearchOptions::goal_at_generation the exhaustive search
 * also lowers \f$ z \f$ at line 12, by a compare and swap that never
 * raises it, when the successor v is a goal of \f$ h( v ) = 0 \f$ not
 * pruned (on a DeferredDomain at line 26, by the owner, which has
 * \f$ h( v ) \f$), so that L and the budgets of all the workers tighten
 * before the goal is selected; a goal is recorded when it is selected, as
 * without the option, and the one of the final \f$ z \f$ is selected,
 * since its \f$ f = z \f$ is not above L at any time. A goal selected is
 * then compared with the g of the goal recorded before, kept apart from
 * \f$ z \f$ under the lock of the goal.
 *
 * With SearchOptions::bound_mode set to BoundMode::prove and a finite
 * upper bound U [see AStar], the incumbent starts at U', the least cost
 * cut [see TieGapLimit::cuts()], so that lines 6, 12 and 20 prune every
 * node of \f$ f \geq U' \f$ (on a DeferredDomain, the successors of
 * \f$ g \geq U' \f$ before their owner computes their heuristic), a
 * BudgetDomain gets the budget \f$ L - g( u ) \f$ of
 * \f$ L = \min\{ U , z \} \f$, and the search ends
 * with Status::bound_optimal, no path and the cost U if no goal cheaper
 * than U is selected; the weight must be 1. Whatever the order of the
 * expansions, the outcome (an optimal path cheaper than U, or U proven
 * optimal) is the same at every run.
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

#ifndef __PBeFS_HDAStar
 #define __PBeFS_HDAStar
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <memory>

#include <mutex>

#include <optional>

#include <stdexcept>

#include <string>

#include <thread>

#include <type_traits>

#include <vector>

#include "ADS/Portable.h"

#include "PBeFS/astar/AStar.h"

#include "PBeFS/astar/Distribution.h"

#include "PBeFS/core/Incumbent.h"

#include "PBeFS/core/SearchUtils.h"

#include "ADS/concurrent/EventCount.h"

#include "ADS/parallel/Channels.h"

#include "ADS/parallel/Mailbox.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS ParallelOptions --------------------------*/
/*--------------------------------------------------------------------------*/
/// the options of the parallel searches: those of the sequential search,
/// and the parameters of the parallel ones [see ParallelParams], with
/// batches of 64 nodes flushed every 64 expansions

struct ParallelOptions : public SearchOptions , public ParallelParams {
 };  // end( struct( ParallelOptions ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the parameters of ParallelOptions [see Params.h]

template<>
struct params< ParallelOptions > {
 static constexpr auto table = std::tuple<>();
 using bases = std::tuple< SearchOptions , ParallelParams >;
 };

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS HDAOptions ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the options of HDAStar: those of the parallel searches, the synchronous
/// sends of PRA* and the lending of the nodes to the workers left behind

//! [more-parallel-schemes-sig-hda-options]
struct HDAOptions : public ParallelOptions {

 /// true to push every node to its owner as soon as it is generated, as
 /// in PRA*, instead of packing the nodes in batches
 bool sync_send = false;

 /// if positive, a worker lends the node it is about to expand to the
 /// worker whose best f is the least among those not smaller than its f
 /// plus outsource, which expands it at once; 0 for none
 double outsource = 0;

 /// true for a worker with nothing to expand, once its backoff has stopped
 /// spinning, to sleep until a batch is pushed to it or the search ends;
 /// false to yield the processor at each turn instead
 bool idle_sleep = false;

 HDAOptions( void ) = default;

 /// the options of the parallel searches, with no synchronous send and no
 /// lending
 HDAOptions( const ParallelOptions & o ) : ParallelOptions( o ) {}

 };  // end( struct( HDAOptions ) )
//! [more-parallel-schemes-sig-hda-options]

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the parameters of HDAOptions [see Params.h]

template<>
struct params< HDAOptions > {
 using O = HDAOptions;
 static constexpr auto table = std::tuple(
  param( "sync_send" , &O::sync_send , "the messages sent at once" ) ,
  param( "outsource" , &O::outsource ,
         "the share of the expansions given to idle workers" ) );
 using bases = std::tuple< ParallelOptions >;
 };

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS LockedChannelsOf -------------------------*/
/*--------------------------------------------------------------------------*/
/// the channels of HDAStar whose inboxes are vectors under the lock of the
/// Executor, which a worker takes, waiting for it, to receive [see
/// ADS::LockedChannels]

//! [more-parallel-schemes-sig-locked-channels]
template< ADS::WorkerExecutor Executor >
struct LockedChannelsOf {
 /// the family for the messages Msg
 template< class Msg >
 using type = ADS::LockedChannels< Msg , typename Executor::lock_type >;
 };  // end( struct( LockedChannelsOf ) )
//! [more-parallel-schemes-sig-locked-channels]

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
namespace detail {

 /// the Solution sol of an exhaustive search [see TieGapLimit], from its
 /// best goal, if any: the path to it if it is cheaper than the upper
 /// bound of lim, Status::bound_held with the lower bound proven otherwise
 /// if that is finite, Status::node_limit if limit_hit; path( goal ) gives
 /// the path
 template< class S , class NodeT , class Cost , class D , class Path >
 void finish_exhaustive( S & sol , const NodeT * goal , bool limit_hit ,
                         TieGapLimit< Cost > lim , const D & d ,
                         Path && path ) {
  if( limit_hit ) {
   sol.status = Status::node_limit;
   return;
   }
  if( goal )
   lim.set_incumbent( Cost( goal->g ) );
  if( goal && ( ( ! lim.bounded() ) ||
                cheaper( double( goal->g ) , lim.upper_bound() ,
                         lim.tolerance() ) ) ) {
   sol.status = Status::solved;
   sol.bound = Cost( goal->g );
   sol.path = path( goal );
   sol.cost = std::min( Cost( goal->g ) , Cost( path_cost( d , sol.path ) ) );
   }
  else
   if( lim.bounded() ) {
    sol.status = Status::bound_held;
    sol.bound = goal ? Cost( goal->g ) : lim.limit_cost();
    }
  }

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS HDAStar ------------------------------*/
/*--------------------------------------------------------------------------*/
/// Hash Distributed A* on a shared-memory machine
/** Every worker runs A* on its own OPEN and CLOSED lists, and a global
 * function Dist assigns every state to the worker that owns it: a node
 * generated by a worker is sent to its owner, which checks it against its
 * closed list and possibly adds it to its OPEN list [see section 4.1 of
 * Fukunaga et al., 2017, and Kishimoto, Fukunaga and Botea, AIJ 2013].
 * Nodes are sent asynchronously, packed in batches of batch nodes, and an
 * outbox not yet full is flushed every flush_period expansions and before
 * the worker waits. The goal test is done at the expansion, the cost of
 * the best goal found (the incumbent) prunes every node with f not
 * smaller, and the search ends when no worker has a node with f smaller
 * than the incumbent and no node is traveling, which the mailbox of ADS
 * detects.
 *
 * The node of a state belongs to its owner, which is the only worker that
 * writes it. The nodes are those of the entries of Open, by default those
 * of AStar: on a ReversibleDomain a CompactNode, whose message carries the
 * operator and not the parent, 16 bytes instead of 40 on the 15-puzzle,
 * the path being rebuilt from the goal backward by looking up each state
 * in CLOSED of the workers after all of them have finished [see
 * trace_back()]; otherwise a Node, whose parent pointers cross the workers
 * and are followed only then. The messages store g and h as the nodes do
 * [see stored_cost_t]. A distribution whose owners follow the moves [see
 * IncrementalDistribution] gives the owners of the successors from the key
 * of the state expanded, which a node of search_node_t< D > does not
 * keep: it is computed from the state at each expansion, and the
 * successors get theirs from it, so that neither the node nor the message
 * carries it; with the nodes of search_node_t< D , NodeKey::stored > both
 * carry it (24 bytes each on the 15-puzzle), with the same owners and
 * counts. CLOSED has the places S [see ClosedSlots].
 * The successors that a worker keeps are inserted after it has generated
 * them all, their slots prefetched as those of the nodes received.
 *
 * The channels between the workers are the family ChannelsOf, by default
 * the one of ADS for the Executor, which never waits; with
 * LockedChannelsOf< Executor > an inbox is a vector under a lock, which the
 * receiver takes waiting for it, and with the option sync_send every node
 * is pushed alone as soon as it is generated. The two together are PRA*,
 * the Parallel Retracting A* of Evett et al. (1995) without the retraction,
 * whose communication is synchronous at both ends, and with the
 * AbstractStateDistribution they are APRA* [see Burns et al., JAIR 2010,
 * who compare the four combinations of synchronous and asynchronous sends
 * and receives]. With the option outsource positive, a worker publishes
 * the f of the node it is about to expand, and lends the node to the
 * worker whose published f is the least among those at least outsource
 * above it, if there is one: the borrower expands it at once and sends its
 * successors to their owners, while the node stays in the CLOSED list of
 * its owner; this moves work from a worker whose nodes are much better
 * than those of the others, which the distribution alone cannot do. A lent
 * node is never lent again, and the lender takes the published f of the
 * borrower down to that of the node, so that a worker is lent no node more
 * until it runs and publishes its f again: one without a core (more
 * workers than cores) does not gather in its inbox the best nodes of the
 * others, which would then advance by one generation at each turn of the
 * scheduler while the workers that run expand above the optimum. On a
 * DeferredDomain the successors travel with h = 0, and their owner
 * computes h only for the states not yet in its CLOSED list, once each
 * (the counter evaluated, summed over the workers), as AStar does; a dead
 * end [see DeadEndDomain] is stored closed by its owner, and counted in
 * generated and sent, since only the owner proves it. With
 * SearchOptions::lazy_heuristic, the successors travel with f of the
 * parent less their g, and the owner stores them with the larger of that
 * and of the cheap heuristic [see CheapHeuristicDomain], computing h when
 * it selects the state, as AStar does, unless the Domain marks the cheap
 * value exact [see ExactCheapHeuristicDomain]. With
 * SearchOptions::batch_heuristic, on a BatchHeuristicDomain and without
 * the lazy A*, the heuristic comes from heuristic_batch(): on a
 * DeferredDomain the owner evaluates in one call the new states of each
 * inbox and of the successors that it keeps from one expansion, those not
 * in its CLOSED list and not pruned by their g, each once (the counter
 * evaluated adds the states of the batches to the root, evaluated alone);
 * on another Domain the worker that expands evaluates in one call the
 * successors not pruned by their g alone, each once, before it sends
 * them, and a dead end of the batch is generated but not sent. With one worker the search and its counters are
 * those without the option when the batch gives the values of the
 * heuristic; with more, a state evaluated may be pruned at its insertion
 * by an incumbent lowered meanwhile.
 * Observer is called at the events of the search [see SearchObserver.h],
 * with a message for each node sent. */

template< Domain D , class Dist = StateHashDistribution< D > ,
          ADS::WorkerExecutor Executor = ADS::ThreadPool ,
          class Open = search_open_t< D > ,
          class ChannelsOf = ADS::ChannelsOf< Executor > ,
          ClosedSlots S = ClosedSlots::index ,
          class Observer = NullObserver >
class HDAStar {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using State = state_t< D >;                       ///< the state type
 using Cost = cost_t< D >;                         ///< the cost type
 using NodeT = std::remove_pointer_t< decltype(
  std::declval< Open & >().top().node ) >;        ///< the node type
 using SolutionT = Solution< State , Cost >;       ///< the solution type

 static_assert( ParentNode< NodeT > || ReversibleDomain< D > ,
                "HDAStar: nodes without the parent need a ReversibleDomain" );

 /// the type in which the nodes and the messages store g and h [see
 /// stored_cost_t]
 using SCost = decltype( NodeT::g );

 /// the key of a state in a message, if the nodes store it [see NodeKey]
 using MsgKey = KeyOf< KeyedNode< NodeT > >;

 /// a node traveling to its owner, with the pointer to its parent
 struct WideMsg {
  State s;
  SCost g;
  SCost h;
  NodeT * parent;
  ADS_NO_UNIQUE_ADDRESS OperatorOf< D > o;        // the operator of s
  ADS_NO_UNIQUE_ADDRESS MsgKey key;                // the key of s
  bool lent = false;            // s is lent, parent being its own node
  };

 /// a node traveling to its owner, its parent given by its operator
 struct CompactMsg {
  State s;
  SCost g;
  SCost h;
  ADS_NO_UNIQUE_ADDRESS MsgKey key;                // the key of s
  ADS_NO_UNIQUE_ADDRESS OperatorOf< D > o;        // the operator of s
  bool lent = false;                               // s is lent
  };

 /// a node traveling to its owner: with the parent pointer if the nodes
 /// have one
 using Msg = std::conditional_t< ParentNode< NodeT > , WideMsg ,
                                 CompactMsg >;

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the Domain and the distribution (which must
 /// outlive the HDAStar); throws std::invalid_argument if the options ask
 /// for the exhaustive termination or BoundMode::prove with a weight other
 /// than 1 [see TieGapLimit]

 HDAStar( const D & domain , const Dist & dist ,
          const HDAOptions & options = {} )
  : f_domain( domain ) , f_dist( dist ) , f_options( options ) ,
    f_w( domain , options ) , f_lim( options , "HDAStar" ) {
  f_options.normalize();
  if( f_lim.on() && ! f_w.unit() )
   throw( std::invalid_argument( "HDAStar: the exhaustive search takes "
                                 "the weight 1" ) );
  if( ( options.bound_mode == BoundMode::prove ) && ! f_w.unit() )
   throw( std::invalid_argument( "HDAStar: the prove mode takes the "
                                 "weight 1" ) );
  }

/*------------------------- OTHER INITIALIZATIONS --------------------------*/
 /// sets the Executor that runs the workers, which must outlive the
 /// searches; without it, each search builds one of as many threads as
 /// there are workers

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
  const unsigned p = f_options.threads;
  Stopwatch clock;
  Observer & obs = f_obs.get( "HDAStar" );
  obs.on_start( p );
  Shared sh( p , f_options.sync_send ? 1 : f_options.batch , clock );
  if( f_lim.proving() )               // BoundMode::prove: z starts at U'
   sh.inc.reset( f_lim.cut_cost() );

  // the root, which its owner inserts before the first expansion
  const State s0 = f_domain.initial_state();
  const Cost h0 = Cost( f_domain.heuristic( s0 ) );
  if( h0 == infinite_cost< Cost >() )
   sh.h0 = h0;                    // a dead end, not inserted
  else {
   sh.root.emplace( msg( s0 , Cost( 0 ) , h0 , nullptr , no_op ,
                         distribution_key< D >( f_dist , s0 ) ) );
   sh.h0 = sh.root->h;
   }
  sh.root_owner = f_dist.owner( s0 , p );

  std::vector< std::unique_ptr< Worker > > w( p );
  for( unsigned i = 0 ; i < p ; ++i )
   w[ i ] = std::make_unique< Worker >( *this , sh , i , obs );

  // the weight 1 known at compile time, so that A* pays nothing for it
  // and the first exception of a worker ends the others and is thrown again
  const auto stop = [ & ] { sh.mail.stop(); };
  if( f_w.unit() )
   run_turns( f_ex , p , [ & ]( unsigned i ) {
    return( w[ i ]->turn( UnitWeight< Cost >( f_w.tolerance() ) ) );
    } , stop );
  else
   run_turns( f_ex , p , [ & ]( unsigned i ) {
    return( w[ i ]->turn( f_w ) );
    } , stop );

  SolutionT sol;
  SearchStats & st = sol.stats;
  for( auto & x : w ) {
   st.add_worker( x->f_st , x->f_pool.size() );
   st.evaluated += x->f_st.evaluated;
   st.goals_generated += x->f_st.goals_generated;
   st.sleeps += x->f_st.sleeps;
   st.sent += x->f_st.sent;
   st.messages += sh.mail.batches( x->f_id );
   st.bytes_nodes += x->f_pool.bytes();
   st.bytes_closed += x->f_table.bytes();
   st.bytes_open += x->f_open_peak * open_entry_bytes< Open >();
   }
  st.bytes = st.bytes_nodes + st.bytes_closed + st.bytes_open;
  st.sent_bytes = st.sent * sizeof( Msg );
  sol.improvements = std::move( sh.inc.payload().improvements );
  // the node of least g of a state in CLOSED of the workers, once they
  // have finished, since a distribution with per_worker may leave a copy
  // of it in more of them [see trace_back()]
  const auto find = [ & ]( const State & t ) -> const NodeT * {
   const std::uint64_t h = f_domain.hash( t );
   const NodeT * best = nullptr;
   for( auto & x : w )
    if( const NodeT * n = x->f_table.find( t , h ) )
     if( ( ! best ) || ( n->g < best->g ) )
      best = n;
   return( best );
   };
  const auto path = [ & ]( const NodeT * goal ) {
   return( path_to( f_domain , goal , find ) );
   };
  if( f_lim.on() )
   detail::finish_exhaustive( sol , sh.inc.payload().goal ,
                              sh.limit_hit.load() , f_lim , f_domain , path );
  else
   finish_solution( sol , sh.inc.payload().goal , sh.limit_hit.load() ,
                    sh.h0 , f_w , f_domain , path );
  if( sol.status == Status::node_limit )   // or the time, or the flag
   sol.status = sh.limit_status.load();
  if( f_lim.proving() && ( sol.status == Status::unsolvable ) ) {
   sol.status = Status::bound_optimal;
   sol.cost = sol.bound = f_lim.bound_cost();
   }
  st.seconds = clock.seconds();
  obs.on_finish();
  return( sol );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 /// the message of the node of s, of cost g and heuristic h, reached from
 /// parent by op, of key key; the parent dropped if Msg has no pointer

 static Msg msg( const State & s , Cost g , Cost h , NodeT * parent ,
                 std::uint8_t op , std::uint32_t key , bool lent = false ) {
  const SCost gs = store_cost< SCost >( g ) , hs = store_cost< SCost >( h );
  if constexpr( ParentNode< NodeT > )
   return( Msg{ s , gs , hs , parent , op , key , lent } );
  else {
   static_cast< void >( parent );
   return( Msg{ s , gs , hs , key , op , lent } );
   }
  }

 using Mailbox = ADS::Mailbox< Msg ,
                               typename ChannelsOf::template type< Msg > >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // what goes with the incumbent: the goal, its g and the incumbents of an
 // anytime search

 struct Record : GoalRecord< NodeT * , typename SolutionT::Improvement > {
  Cost goal_g = infinite_cost< Cost >();
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the data shared by the workers

 struct Shared {

  Shared( unsigned np , std::size_t nb , const Stopwatch & c )
   : p( np ) , batch( nb ) , mail( np , nb ) , clock( c ) ,
     best( new Best[ np ] ) , idle( new ADS::EventCount[ np ] ) {}

  // the best f of a worker and the turns of its loop, which it publishes
  struct alignas( cache_line ) Best {
   std::atomic< Cost > f{ infinite_cost< Cost >() };
   std::atomic< std::uint64_t > beat{ 0 };
   };

  unsigned p;                                   // the number of workers
  std::size_t batch;                            // messages in a batch
  Mailbox mail;                                 // the messages
  std::optional< Msg > root;                    // the root
  unsigned root_owner = 0;                      // its owner
  // the incumbent, with its goal, the g of the goal (which a goal
  // generated by the exhaustive search may leave above the incumbent) and
  // the incumbents of an anytime search
  SharedIncumbent< Cost , Record > inc{ infinite_cost< Cost >() };
  std::atomic< bool > limit_hit{ false };
  std::atomic< Status > limit_status{ Status::node_limit };  // which one
  const Stopwatch & clock;                      // started at the start
  Cost h0{};                                    // the h of the root
  std::unique_ptr< Best[] > best;               // the best f of each one
  std::unique_ptr< ADS::EventCount[] > idle;    // the sleep of each one
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // a worker: its OPEN and CLOSED lists, its outboxes and its counters

 struct alignas( cache_line ) Worker {

  // the states of a call of heuristic_batch(), and the place in it of
  // each node or successor given
  struct Batch {
   detail::HeuristicBatch< D > b;
   std::vector< std::size_t > at;
   };

  // a successor waiting for its h: its state, the cost of its edge, its
  // operator
  struct Kid {
   State s;
   Cost c;
   std::uint8_t op;
   };

  Worker( const HDAStar & a , Shared & s , unsigned i , Observer & o )
   : f_a( a ) , f_sh( s ) , f_id( i ) , f_dist( a.f_dist ) ,
     f_hold( s.mail , i , s.batch ) , f_obs( o ) {}

  // a turn of the main loop, with the rules of w [see Weight and
  // UnitWeight]: false when the worker has ended
  template< class W >
  bool turn( const W & w ) {
   if( ! f_started ) {
    f_started = true;
    if( ( f_id == f_sh.root_owner ) && f_sh.root )
     insert( w , *f_sh.root , f_a.f_domain.hash( f_sh.root->s ) );
    v_beat.assign( f_sh.p , 0 );
    v_dirty.assign( f_sh.p , 0 );
    }
   if( f_sh.mail.stopped() )
    return( false );
   f_sh.best[ f_id ].beat.store( ++f_beat , std::memory_order_relaxed );
   // after the messages that idle() has received, if any
   f_sh.mail.poll( f_id , [ & ]( Msg && m ) {
    v_in.push_back( std::move( m ) );
    } );
   if( const std::size_t n = v_in.size() ) {
    // the hashes and the prefetches of the whole batch first, so that
    // the cache misses of the lookups overlap
    v_hash.resize( n );
    for( std::size_t k = 0 ; k < n ; ++k ) {
     v_hash[ k ] = f_a.f_domain.hash( v_in[ k ].s );
     f_table.prefetch( v_hash[ k ] );
     }
    evaluate_new( w , v_in , v_hash , f_bin );
    for( std::size_t k = 0 ; k < n ; ++k )
     if( v_in[ k ].lent )
      expand_lent( w , v_in[ k ] );
     else
      insert( w , v_in[ k ] , v_hash[ k ] , batched( f_bin , k ) );
    v_in.clear();
    }

   f_open_peak = std::max( f_open_peak , f_open.size() );
   // the channel of a receiver behind is full: wait for it, polling
   if( f_hold.held() ) {
    pause();
    return( true );
    }

   if( NodeT * n = next( w ) ) {
    f_backoff.reset();
    if( ( f_a.f_options.outsource <= 0 ) || ! lend( n ) )
     expand( w , n );
    if( ++f_since_flush >= f_a.f_options.flush_period ) {
     f_since_flush = 0;
     flush();
     defer( n->g + n->h );
     }
    else
     if( urgent( w ) ) {
      const unsigned to = f_sent_to;
      flush();
      wait_for( to );
      }
    if( f_budget.exhausted( f_pool.size() ) ) {
     f_sh.limit_status.store( f_budget.status() );
     f_sh.limit_hit.store( true );
     f_sh.mail.stop();
     wake_all();
     }
    notify_pushes();
    return( true );
    }

   // nothing to expand: send everything, and end if no worker has work
   // and no message is in transit
   if( f_sh.mail.quiescent( f_id ) ) {
    wake_all();
    return( false );
    }
   idle();
   return( true );
   }

  // the wait of a worker with nothing to do: the backoff on threads,
  // nothing in turns, where the next turn goes to another worker
  void pause( void ) {
   if constexpr( ! InterleavesTurns< Executor > ) {
    notify_pushes();
    f_backoff.pause();
    }
   }

  // the wait of a worker with nothing to expand and its outboxes empty,
  // passive in the mailbox: the backoff while it spins, then, with
  // idle_sleep, the sleep on the event count until its inbox has messages,
  // which it keeps in v_in for the next turn, or the search has ended;
  // the others are told of its batches first, so that two workers never
  // sleep each waiting for the messages of the other
  void idle( void ) {
   if constexpr( ! InterleavesTurns< Executor > ) {
    notify_pushes();
    if( ( ! f_a.f_options.idle_sleep ) || f_backoff.spinning() ||
        ( f_sh.mail.pending( f_id ) > 0 ) ) {
     f_backoff.pause();
     return;
     }
    ++f_st.sleeps;
    f_sh.idle[ f_id ].await( [ & ] {
     return( f_sh.mail.terminated() ||
             ( f_sh.mail.poll( f_id , [ & ]( Msg && m ) {
                v_in.push_back( std::move( m ) );
                } ) > 0 ) );
     } , 0 );
    }
   }

  // the worker to written in the outboxes, for notify_pushes()
  void sent_to( unsigned to ) {
   if constexpr( ! InterleavesTurns< Executor > )
    if( ! v_dirty[ to ] ) {
     v_dirty[ to ] = 1;
     v_dests.push_back( to );
     }
   }

  // if this worker has pushed a batch since the last call, wakes the
  // workers written in its outboxes since they were last all empty, among
  // which are the receivers of the batch; a fence and a read for each one
  // that does not sleep [see ADS::EventCount]
  void notify_pushes( void ) {
   if constexpr( ! InterleavesTurns< Executor > )
    if( f_a.f_options.idle_sleep ) {
     const std::uint64_t b = f_sh.mail.batches( f_id );
     if( b == f_pushed )
      return;
     f_pushed = b;
     for( unsigned j : v_dests )
      f_sh.idle[ j ].notify();
     if( f_sh.mail.pending( f_id ) == 0 ) {
      for( unsigned j : v_dests )
       v_dirty[ j ] = 0;
      v_dests.clear();
      }
     }
   }

  // wakes all the sleeping workers, at the end of the search
  void wake_all( void ) {
   if constexpr( ! InterleavesTurns< Executor > )
    if( f_a.f_options.idle_sleep )
     for( unsigned j = 0 ; j < f_sh.p ; ++j )
      f_sh.idle[ j ].notify();
   }

  // yields the processor, up to 64 times, until the worker j has turned its
  // loop: the node just pushed to it is better than any of this worker
  void wait_for( unsigned j ) {
   if constexpr( InterleavesTurns< Executor > )
    return;
   const auto b = f_sh.best[ j ].beat.load( std::memory_order_relaxed );
   for( unsigned k = 0 ; ( k < 64 ) && ! f_sh.mail.stopped() &&
                         ( f_sh.best[ j ].beat.load(
                            std::memory_order_relaxed ) == b ) ; ++k )
    std::this_thread::yield();
   }

  // the outboxes pushed, and the sleeping workers woken
  void flush( void ) {
   f_sh.mail.flush( f_id );
   f_sent_key = infinite_cost< double >();
   notify_pushes();
   }

  // true if a node sent since the last flush has a key smaller than that of
  // the first entry of OPEN, the next node to expand: left in its outbox,
  // its owner would wait for it while this worker expands worse nodes
  template< class W >
  bool urgent( const W & w ) {
   if( ( f_sent_key == infinite_cost< double >() ) || f_open.empty() )
    return( false );
   const OpenEntry< NodeT > e = f_open.top();
   return( f_sent_key < double( w.key( e.g , e.node->h ) ) );
   }

  // yields the processor while a worker whose published f is smaller than
  // f has not run since the last call, flush_period expansions before, up
  // to 64 times: it is waiting for a core, which the yields may give it
  void defer( Cost f ) {
   if constexpr( InterleavesTurns< Executor > )
    return;
   v_stalled.clear();
   for( unsigned j = 0 ; j < f_sh.p ; ++j ) {
    const auto b = f_sh.best[ j ].beat.load( std::memory_order_relaxed );
    if( ( j != f_id ) && ( b == v_beat[ j ] ) &&
        ( f_sh.best[ j ].f.load( std::memory_order_relaxed ) < f ) )
     v_stalled.push_back( j );
    v_beat[ j ] = b;
    }
   for( unsigned k = 0 ; ( k < 64 ) && ! v_stalled.empty() &&
                         ! f_sh.mail.stopped() ; ++k ) {
    std::this_thread::yield();
    std::erase_if( v_stalled , [ & ]( unsigned j ) {
     return( f_sh.best[ j ].beat.load( std::memory_order_relaxed ) !=
             v_beat[ j ] );
     } );
    }
   }

  // the best node of OPEN with f' < incumbent (any node, if anytime) not
  // pruned, removed; nullptr if none; its f, or the infinity, published
  template< class W >
  NodeT * next( const W & w ) {
   NodeT * n = nullptr;
   while( ! f_open.empty() ) {
    const OpenEntry< NodeT > e = f_open.top();
    if( e.stale() ) {
     f_open.pop();
     f_obs.on_open_pop( f_id , f_open.size() );
     continue;
     }
    const Cost z = f_sh.inc.value();
    if( f_exh ? limit().template beyond< Open >( w.key( e.g , e.node->h ) )
              : ! w.live( w.key( e.g , e.node->h ) , z ) )   // the key of e
     break;
    f_open.pop();
    f_obs.on_open_pop( f_id , f_open.size() );
    if( ! w.unit() && w.prunes( e.g , e.node->h , z ) )
     continue;                  // with the weight 1, live is f < z already
    if constexpr( DeferredDomain< D > )
     if( e.node->cheap ) {      // the lazy A*: the heuristic at the selection
      NodeT * u = e.node;
      u->cheap = false;
      const Cost hu = heuristic_or_dead( f_a.f_domain , u->state );
      ++f_st.evaluated;
      if( hu == infinite_cost< Cost >() ) {
       u->closed = true;        // a dead end, kept closed
       continue;
       }
      if( hu > u->h ) {
       store_h( *u , hu );
       f_open.push( u , u->g , w.key( u->g , hu ) );
       f_obs.on_open_push( f_id , f_open.size() );
       continue;
       }
      }
    n = e.node;
    break;
    }
   f_sh.best[ f_id ].f.store( n ? n->g + n->h : infinite_cost< Cost >() ,
                              std::memory_order_relaxed );
   return( n );
   }

  // lends n, which is not a goal, to the worker whose published f is the
  // least among those not smaller than f( n ) plus the gap; false if no
  // worker is that far behind
  bool lend( NodeT * n ) {
   const double f = double( n->g + n->h ) + f_a.f_options.outsource;
   unsigned to = f_id;
   Cost best = infinite_cost< Cost >();
   for( unsigned j = 0 ; j < f_sh.p ; ++j ) {
    if( j == f_id )
     continue;
    const Cost fj = f_sh.best[ j ].f.load( std::memory_order_relaxed );
    if( ( double( fj ) >= f ) && ( ( to == f_id ) || ( fj < best ) ) ) {
     best = fj;
     to = j;
     }
    }
   if( ( to == f_id ) || f_a.f_domain.is_goal( n->state ) )
    return( false );
   // the published f of the borrower taken down to f( n ), unless it has
   // published another one meanwhile
   if( ! f_sh.best[ to ].f.compare_exchange_strong( best , n->g + n->h ,
                                               std::memory_order_relaxed ) )
    return( false );
   n->closed = true;
   n->expanded = true;
   f_hold.send( to , msg( n->state , n->g , n->h , n , n->op ,
                          stored_key( *n ) , true ) );
   sent_to( to );
   f_sh.mail.flush( f_id );
   ++f_st.sent;
   f_obs.on_message( f_id , to , 1 );
   return( true );
   }

  // expands the node lent by its owner, which keeps it in its CLOSED list
  template< class W >
  void expand_lent( const W & w , const Msg & m ) {
   if( cut( w , m.g , m.h ) )
    return;
   ++f_st.expanded;
   f_obs.on_expand( f_id , m.s , Cost( m.g ) , Cost( m.h ) ,
                    w.key( m.g , m.h ) );
   generate( w , m.s , m.g , m.h , m.o.op , key_of( m ) , parent_of( m ) );
   }

  // expands n, or records it as the incumbent if it is a goal
  template< class W >
  void expand( const W & w , NodeT * n ) {
   n->closed = true;
   ++f_st.expanded;
   if( n->expanded )
    ++f_st.reexpanded;
   n->expanded = true;
   if constexpr( observes< Observer > )
    with_parent_state( f_a.f_domain , *n , [ & ]( const State * ps ) {
     f_obs.on_expand( f_id , n->state , Cost( n->g ) , Cost( n->h ) ,
                      w.key( n->g , n->h ) , ps );
     } );

   if( f_a.f_domain.is_goal( n->state ) ) {
    // the exhaustive search compares with the g of the goal recorded,
    // since a goal generated may have lowered the incumbent below it
    const auto record = [ & ]( Record & r ) {
     f_obs.on_solution( f_id , Cost( n->g ) );
     r.goal = n;
     r.goal_g = n->g;
     if( f_a.f_w.anytime() )
      r.improvements.push_back( { n->g , f_sh.h0 , f_st.expanded ,
                                  f_sh.clock.seconds() } );
     };
    if( f_exh )
     f_sh.inc.locked( [ & ]( Record & r ) {
      if( ( n->g < r.goal_g ) || tie_goal( n , r ) ) {
       record( r );
       ( void ) lower( n->g );
       }
      } );
    else
     ( void ) f_sh.inc.improve( n->g , record );
    return;
    }

   generate( w , n->state , n->g , n->h , n->op , key_of( *n ) , n );
   }

  // the key of the state of n for the distribution: the one stored in n,
  // or else computed from the state [see NodeKey]
  std::uint32_t key_of( const NodeT & n ) const {
   if constexpr( KeyedNode< NodeT > )
    return( n.key );
   else
    return( distribution_key< D >( f_dist , n.state ) );
   }

  // the key of the state of m: the one it carries, or else computed
  std::uint32_t key_of( const Msg & m ) const {
   if constexpr( KeyedNode< NodeT > )
    return( m.key.key() );
   else
    return( distribution_key< D >( f_dist , m.s ) );
   }

  // the key stored in n, 0 if NodeT has none
  static std::uint32_t stored_key( const NodeT & n ) noexcept {
   if constexpr( KeyedNode< NodeT > )
    return( n.key );
   else {
    static_cast< void >( n );
    return( 0 );
    }
   }

  // sends the successors of the state s of the node n, of cost g and
  // heuristic h, generated by op, of key key, to their owners
  template< class W >
  void generate( const W & w , const State & s , Cost gs , Cost h ,
                 std::uint8_t op , std::uint32_t key , NodeT * n ) {
   const auto owner = successor_owners< D >( f_dist , s , key , f_sh.p );
   // a successor generated, sent to its owner or kept
   const auto place = [ & ]( const State & t , Cost c , Cost ht ,
                             std::uint8_t ot ) {
    if( ( narrow_node< NodeT > || f_bat ) &&
        ( ht == infinite_cost< Cost >() ) )
     return;              // a dead end, generated but not sent
    const Cost g = gs + c;
    if constexpr( observes< Observer > )
     f_obs.on_generate( f_id , t , & s , g , ht );
    if( cut( w , g , ht ) )
     return;
    if constexpr( ! DeferredDomain< D > )  // a goal generated within L
     if( f_gen && ( ht == Cost( 0 ) ) && f_a.f_domain.is_goal( t ) &&
         lower( g ) ) {
      ++f_st.goals_generated;
      f_obs.on_solution( f_id , g );
      }
    const auto [ dst , key ] = owner( t );
    if( dst == f_id ) {
     const std::uint64_t hk = f_a.f_domain.hash( t );
     f_table.prefetch( hk );
     v_local.push_back( msg( t , g , ht , n , ot , key ) );
     v_lhash.push_back( hk );
     return;
     }
    f_hold.send( dst , msg( t , g , ht , n , ot , key ) );
    sent_to( dst );
    if( const double k = double( w.key( g , ht ) ) ; k < f_sent_key ) {
     f_sent_key = k;
     f_sent_to = dst;
     }
    ++f_st.sent;
    if constexpr( observes< Observer > )
     f_obs.on_message( f_id , dst , 1 );
    };
   const auto each = [ & ]( const State & t , Cost c , Cost ht ,
                            std::uint8_t ot ) {
    ++f_st.generated;
    place( t , c , ht , ot );
    };
   if constexpr( DeferredDomain< D > )   // h 0 until the owner computes it
    for_each_deferred_child( f_a.f_domain , s , op ,
                             [ & ]( const State & t , Cost c ,
                                    std::uint8_t ot ) {
     // or, for the lazy A*, f of the parent less g
     each( t , c , f_a.f_options.lazy_heuristic && ( h > c ) ? Cost( h - c )
                                                           : Cost( 0 ) ,
           ot );
     } );
   else {
    const auto children = [ & ]( auto && f ) {
     if constexpr( WorkerBudgetDomain< D > || WorkerDomain< D > ||
                   BudgetDomain< D > )
      for_each_child( f_a.f_domain , s , h , op , WorkerIndex{ f_id } ,
                      ( f_exh || f_a.f_lim.proving() )
                      ? limit().budget( gs )
                      : SuccessorBudget< Cost >{ infinite_cost< Cost >() } ,
                      f );
     else
      for_each_child( f_a.f_domain , s , h , op , f );
     };
    if( f_bat ) {
     // the successors not pruned by g alone, each state once, evaluated
     // in one batch before they are sent
     v_kids.clear();
     f_bloc.b.clear();
     f_bloc.at.clear();
     children( [ & ]( const State & t , Cost c , Cost ,
                      std::uint8_t ot ) {
      ++f_st.generated;
      if( cut( w , Cost( gs + c ) , Cost( 0 ) ) )
       return;
      f_bloc.at.push_back( f_bloc.b.add( t , f_a.f_domain.hash( t ) ) );
      v_kids.push_back( Kid{ t , c , ot } );
      } );
     f_bloc.b.evaluate( f_a.f_domain );
     for( std::size_t k = 0 ; k < v_kids.size() ; ++k )
      place( v_kids[ k ].s , v_kids[ k ].c , f_bloc.b[ f_bloc.at[ k ] ] ,
             v_kids[ k ].op );
     }
    else
     children( each );
    }
   // the successors kept, whose slots are now prefetched
   evaluate_new( w , v_local , v_lhash , f_bloc );
   for( std::size_t k = 0 ; k < v_local.size() ; ++k )
    insert( w , v_local[ k ] , v_lhash[ k ] , batched( f_bloc , k ) );
   v_local.clear();
   v_lhash.clear();
   }

  // on a DeferredDomain with the batches, the states of the nodes of v,
  // of hashes hv, that are not lent, not pruned by their g and h and not
  // in CLOSED, each once, evaluated in one batch in bt
  template< class W >
  void evaluate_new( const W & w , const std::vector< Msg > & v ,
                     const std::vector< std::uint64_t > & hv , Batch & bt )
  {
   if constexpr( DeferredDomain< D > )
    if( f_bat ) {
     bt.b.clear();
     bt.at.assign( v.size() , bt.b.none );
     for( std::size_t k = 0 ; k < v.size() ; ++k )
      if( ( ! v[ k ].lent ) && ( ! cut( w , v[ k ].g , v[ k ].h ) ) &&
          ( ! f_table.find( v[ k ].s , hv[ k ] ) ) )
       bt.at[ k ] = bt.b.add( v[ k ].s , hv[ k ] );
     bt.b.evaluate( f_a.f_domain );
     f_st.evaluated += bt.b.size();
     return;
     }
   static_cast< void >( w );
   static_cast< void >( v );
   static_cast< void >( hv );
   static_cast< void >( bt );
   }

  // the address of the h of the node k given to evaluate_new() with bt,
  // nullptr if it was not evaluated there
  const Cost * batched( const Batch & bt , std::size_t k ) const {
   if constexpr( DeferredDomain< D > )
    if( f_bat )
     return( bt.b.value( bt.at[ k ] ) );
   static_cast< void >( bt );
   static_cast< void >( k );
   return( nullptr );
   }

  // the parent of the node of m, nullptr if Msg has no pointer
  static NodeT * parent_of( const Msg & m ) noexcept {
   if constexpr( ParentNode< NodeT > )
    return( m.parent );
   else {
    static_cast< void >( m );
    return( nullptr );
    }
   }

  // the heuristic of the parent of the node of m
  Cost parent_h( const Msg & m ) const {
   if constexpr( ParentNode< NodeT > )
    return( m.parent->h );
   else
    return( Cost( f_a.f_domain.heuristic(
                   f_a.f_domain.predecessor( m.s , m.o.op ) ) ) );
   }

  // adds the node of m, whose state has hash h, to OPEN, unless it is a
  // duplicate; on a DeferredDomain, hb is the address of the heuristic of
  // the state computed in a batch, nullptr if it was not
  template< class W >
  void insert( const W & w , const Msg & m , std::uint64_t h ,
               const Cost * hb = nullptr ) {
   static_cast< void >( hb );
   const auto prunes = [ & ]( Cost hm ) {
    return( cut( w , m.g , hm ) );
    };
   if( prunes( m.h ) )
    return;
   Cost hm = m.h;
   bool exact = false;   // the cheap heuristic is h [see CheapEstimate]
   auto [ x , fresh ] = f_table.find_or_insert( m.s , h , [ & ] {
    if constexpr( DeferredDomain< D > ) {
     if( f_a.f_options.lazy_heuristic ) {
      const CheapEstimate< Cost > ce = cheap_estimate( f_a.f_domain , m.s );
      hm = std::max( hm , ce.value );
      exact = ce.exact;
      }
     else
      if( hb )
       hm = *hb;
      else {
       hm = heuristic_or_dead( f_a.f_domain , m.s );
       ++f_st.evaluated;
       }
     }
    NodeT * y = f_pool.allocate();
    *y = make_node< NodeT >( m.s , m.g , hm , parent_of( m ) , m.o.op ,
                             m.key.key() );
    if constexpr( DeferredDomain< D > )
     y->cheap = f_a.f_options.lazy_heuristic && ! exact;
    return( y );
    } );
   if constexpr( DeferredDomain< D > ) {
    const bool dead = fresh ? ( hm == infinite_cost< Cost >() )
                            : dead_end_node( *x );
    if( ! fresh )
     hm = x->h;
    if( dead ) {
     x->closed = true;   // a dead end, kept closed
     return;
     }
    if( prunes( hm ) )   // stored, pushed if reached by a cheaper path
     return;
    // a goal generated within L, tested by its owner, which has its h
    if( f_gen && ( hm == Cost( 0 ) ) && f_a.f_domain.is_goal( m.s ) &&
        lower( Cost( m.g ) ) ) {
     ++f_st.goals_generated;
     f_obs.on_solution( f_id , Cost( m.g ) );
     }
    }
   if( fresh ) {
    f_open.push( x , m.g , w.key( m.g , hm ) );
    f_obs.on_open_push( f_id , f_open.size() );
    return;
    }
   if( w.improves( x->g , m.g , x->closed ,
                   [ & ] { return( parent_h( m ) ); } , hm ) ) {
    x->g = m.g;
    set_parent( *x , parent_of( m ) , m.o.op );
    x->closed = false;
    f_open.push( x , m.g , w.key( m.g , hm ) );
    f_obs.on_open_push( f_id , f_open.size() );
    }
   else {
    // a path of the same g: the parent of the smaller order, and a
    // closed node is not reopened
    if constexpr( OrderedDomain< D > )
     if( detail::same_cost( Cost( m.g ) , Cost( x->g ) ,
                            f_a.f_w.tolerance() ) ) {
      bool b = false;
      const auto & nx = *x;
      with_parent_of( m , [ & ]( const State * ps ) {
       b = ps && detail::better_parent( f_a.f_domain , nx ,
                                        f_a.f_domain.order( *ps ) );
       } );
      if( b )
       set_parent( *x , parent_of( m ) , m.o.op );
      }
    ++f_st.duplicates;
    f_obs.on_duplicate( f_id , m.s , m.g );
    }
   }

  // L of the exhaustive termination for the incumbent read now, which only
  // decreases [see TieGapLimit]
  const TieGapLimit< Cost > & limit( void ) {
   const Cost z = f_sh.inc.value();
   if( z != f_seen ) {
    f_seen = z;
    f_lim.set_incumbent( z );
    }
   return( f_lim );
   }

  // the incumbent lowered to g if g is cheaper, by a compare and swap that
  // never raises it; true if lowered
  bool lower( Cost g ) {
   return( f_sh.inc.lower( g , [ & ]( Cost a , Cost b ) {
    return( cheaper( a , b , f_a.f_w.tolerance() ) );
    } ) );
   }

  // true if a node of cost g and heuristic h is pruned: f > L if the
  // search is exhaustive, by the incumbent and the rules of w otherwise
  template< class W >
  bool cut( const W & w , Cost g , Cost h ) {
   if( f_exh )
    return( limit().template beyond< Open >( w.key( g , h ) ) );
   return( w.prunes( g , h , f_sh.inc.value() ) );
   }

  // true if the goal n, of the g of the goal recorded in r, is of a
  // smaller order than it, on an OrderedDomain; under the lock of the
  // incumbent
  bool tie_goal( const NodeT * n , const Record & r ) const {
   if constexpr( OrderedDomain< D > )
    return( r.goal &&
            detail::same_cost( Cost( n->g ) , r.goal_g ,
                               f_a.f_w.tolerance() ) &&
            ( f_a.f_domain.order( n->state ) <
              f_a.f_domain.order( r.goal->state ) ) );
   else {
    static_cast< void >( n );
    static_cast< void >( r );
    return( false );
    }
   }

  // calls f( p ) with p the address of the state of the parent of the
  // node of m, nullptr if it has none
  template< class F >
  void with_parent_of( const Msg & m , F && f ) const {
   if constexpr( ParentNode< NodeT > )
    f( m.parent ? & m.parent->state : nullptr );
   else
    if( m.o.op == no_op )
     f( static_cast< const State * >( nullptr ) );
    else {
     const State p = f_a.f_domain.predecessor( m.s , m.o.op );
     f( & p );
     }
   }

  const HDAStar & f_a;                          // the search
  Shared & f_sh;                                // the shared data
  unsigned f_id;                                // the index of the worker
  Dist f_dist;                                  // its distribution
  OutboxHold< Mailbox > f_hold;                 // its flow control
  NodePool< NodeT > f_pool;                     // its nodes
  // its CLOSED list, sized for the expected nodes of a worker, if any
  closed_table_t< NodeT , S > f_table{
   f_a.f_options.expected_nodes
   ? closed_table_t< NodeT , S >::slots_for( f_a.f_options.expected_nodes )
   : 1024 , f_pool };
  Open f_open{ make_open< Open >( f_pool ) };   // its OPEN list
  std::size_t f_open_peak = 0;                  // the largest size of it
  std::vector< Msg > v_in;                      // the last inbox received
  std::vector< std::uint64_t > v_hash;          // the hashes of v_in
  std::vector< std::uint64_t > v_beat;          // the turns seen by defer
  std::vector< unsigned > v_stalled;            // the workers it waits for
  std::uint64_t f_beat = 0;                     // the turns of its loop
  // the least key sent since the last flush
  double f_sent_key = infinite_cost< double >();
  unsigned f_sent_to = 0;                       // the worker it went to
  std::vector< Msg > v_local;          // the successors kept by the worker
  std::vector< std::uint64_t > v_lhash;         // the hashes of v_local
  std::vector< Kid > v_kids;           // the successors waiting for h
  Batch f_bin;                                  // the batch of v_in
  Batch f_bloc;                        // that of v_local, or of v_kids
  // the heuristic in batches [see SearchOptions::batch_heuristic]
  bool f_bat = BatchHeuristicDomain< D > &&
               f_a.f_options.batch_heuristic &&
               ! ( DeferredDomain< D > && f_a.f_options.lazy_heuristic );
  SearchStats f_st;                             // its counters
  bool f_started = false;                       // its first turn made
  unsigned f_since_flush = 0;                   // expansions since a flush
  ADS::Backoff f_backoff;                       // its wait for work
  std::uint64_t f_pushed = 0;                   // its batches told
  std::vector< char > v_dirty;                  // the workers in v_dests
  std::vector< unsigned > v_dests;     // written since the outboxes emptied
  bool f_exh = f_a.f_lim.on();                  // the search is exhaustive
  // the goals tested when generated, with the exhaustive termination
  bool f_gen = f_exh && f_a.f_options.goal_at_generation;
  TieGapLimit< Cost > f_lim{ f_a.f_lim };       // its L
  Cost f_seen = infinite_cost< Cost >();        // the incumbent of f_lim
  detail::SearchBudget f_budget{ f_a.f_options , f_a.f_stop ,
                                 f_sh.clock };  // its limits
  ADS_NO_UNIQUE_ADDRESS observer_ref< Observer > f_obs;  // the observer
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const D & f_domain;                                   ///< the Domain
 const Dist & f_dist;                    ///< the work distribution
 HDAOptions f_options;                                 ///< the options
 Weight< Cost > f_w;                                   ///< the weight
 TieGapLimit< Cost > f_lim;            ///< L of the exhaustive termination
 Executor * f_ex = nullptr;                            ///< given, or nullptr
 ADS_NO_UNIQUE_ADDRESS ObserverSlot< Observer > f_obs;  ///< the observer
 const std::atomic< bool > * f_stop = nullptr;         ///< the stop, if any

 };  // end( class( HDAStar ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_HDAStar */

/*--------------------------------------------------------------------------*/
/*--------------------------- End File HDAStar.h ---------------------------*/
/*--------------------------------------------------------------------------*/
