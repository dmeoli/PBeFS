/*--------------------------------------------------------------------------*/
/*---------------------------- File Solution.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the outcome of a search: the class template Solution, the
 * statistics SearchStats collected on the way, the SearchOptions shared
 * by all the searches and detail::SearchBudget, by which they check their
 * limits.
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

#ifndef __PBeFS_Solution
 #define __PBeFS_Solution
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <cstddef>

#include <cstdint>

#include <limits>

#include <vector>

#include "PBeFS/core/Result.h"

#include "PBeFS/core/Params.h"

#include "PBeFS/core/SearchUtils.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// how a search ended: Status is an alias of Outcome [see Result.h], whose
/// solved is reached by a path optimal or within the bound of the weight
/// [see SearchOptions], unsolvable when OPEN empties without a goal,
/// bound_held when the exhaustive search finds no path cheaper than
/// SearchOptions::upper_bound and bound_optimal when the search in
/// BoundMode::prove finds none, U being then the optimal cost [see AStar]

/*--------------------------------------------------------------------------*/
/// what SearchOptions::upper_bound U means to the searches that take it
/** In enumerate, U makes the termination exhaustive [see
 * SearchOptions::tie_gap_abs]. In prove, U is the cost of a path that the
 * caller holds: every node of \f$ g + h \geq U \f$ is pruned, the
 * successors of \f$ g \geq U \f$ before their heuristic is computed,
 * and the search returns either an optimal path among those cheaper than
 * U or, with no path, Status::bound_optimal. */

enum class BoundMode {
 enumerate ,    ///< U bounds the exhaustive termination (the default)
 prove          ///< U is the cost of a known path, to be proven optimal
                ///< or improved
 };

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS BoundStats ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the counters of one iteration of an iterative-deepening search
/** The iteration of bound \f$ \beta \f$: its expansions and generations
 * and, in a parallel search, the expansions and the units searched by
 * each worker in it (empty in a sequential search). */

struct BoundStats {

 double bound = 0;                ///< the bound of the iteration
 std::uint64_t expanded = 0;      ///< its expansions
 std::uint64_t generated = 0;     ///< its successors generated
 std::vector< std::uint64_t > expanded_by;  ///< expansions of each worker
 std::vector< std::uint64_t > units_by;     ///< units searched by each
                                            ///< worker

 };  // end( struct( BoundStats ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS SearchStats ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the counters of a search
/** The vectors have one entry per worker, a single one for a sequential
 * search. The field sent counts the nodes handed to another worker, so
 * that the communication overhead of Jinnai and Fukunaga (JAIR 2017) is
 * \f$ \mathrm{CO} = \mathrm{sent} / \mathrm{generated} \f$, the load
 * balance on the expansions of Kishimoto, Fukunaga and Botea (AIJ 2013) is
 * \f$ \mathrm{LB} = \max_i E_i / ( \frac{1}{p} \sum_i E_i ) \f$,
 * \f$ E_i \f$ being the expansions of the worker \f$ i \f$ in
 * expanded_by. The searches by edges count in evaluated the edges whose
 * cost they have computed [see EdgeDomain], each at most once, and in
 * iterations their searches over the whole graph (the repairs of an
 * anytime search, the lazy searches of MPLP); they are 0 for the others.
 * The search overhead, given the expansions \f$ E_1 \f$ of the sequential
 * search, is \f$ \mathrm{SO} = \mathrm{expanded} / E_1 - 1 \f$. */

struct SearchStats {

 std::uint64_t expanded = 0;      ///< expansions, re-expansions included
 std::uint64_t reexpanded = 0;    ///< expansions of a node already expanded
 std::uint64_t generated = 0;     ///< successors generated
 std::uint64_t duplicates = 0;    ///< generated states already known with
                                  ///< a \f$ g \f$ not larger
 std::uint64_t sent = 0;          ///< nodes sent to another worker
 std::uint64_t messages = 0;      ///< batches of nodes sent
 std::uint64_t merged = 0;        ///< messages merged into another one
                                  ///< in an outbox, of those sent
 std::uint64_t stored = 0;        ///< distinct nodes stored at the end
 std::uint64_t evaluated = 0;     ///< heuristic evaluations, counted by
                                  ///< the searches that defer or cache
                                  ///< them (as many as the nodes stored
                                  ///< in the others), or the edges
                                  ///< evaluated by the searches by edges
 std::uint64_t iterations = 0;    ///< searches over the whole graph
 std::uint64_t goals_generated = 0;  ///< goals that improved the incumbent
                                     ///< when generated [see AStar]
 std::uint64_t under = 0;         ///< underconsistent expansions of an
                                  ///< incremental search
 std::uint64_t relaxes = 0;       ///< Relax messages of HDLPAStar, or the
                                  ///< h lowered by the consistency
                                  ///< procedure of GAAStar
 std::uint64_t invalidates = 0;   ///< Invalidate messages of HDLPAStar
 std::uint64_t wakes = 0;         ///< Wake messages of HDLPAStar
 std::uint64_t rescans = 0;       ///< recomputations of an rhs over all
                                  ///< the predecessors
 std::uint64_t remote_reads = 0;  ///< g read in the table of another
                                  ///< worker
 std::uint64_t phases = 0;        ///< phases run by HDLPAStar
 std::uint64_t restarts = 0;      ///< searches restarted from scratch
 std::uint64_t aborts = 0;        ///< restarts of a repair stopped by
                                  ///< its budget, of the restarts
 std::uint64_t aborted_work = 0;  ///< expansions of the repair stopped by
                                  ///< its budget, of the expansions
 std::uint64_t beyond = 0;        ///< expansions of HDLPAStar whose first
                                  ///< key exceeds \f$ B + k_m \f$ at the
                                  ///< end of the episode
 std::uint64_t frozen = 0;        ///< first expansions of HDLPAStar of a
                                  ///< state, underconsistent and of a
                                  ///< first key not above \f$ B + k_m
                                  ///< \f$ at the end of the episode, whose
                                  ///< g at the end is not above that of
                                  ///< its start: raises undone
 std::uint64_t matched = 0;       ///< expansions of HDLPAStar that LPA*
                                  ///< makes too [see HDLPAStar]: with
                                  ///< aborted_work, excess_beyond,
                                  ///< excess_reexpanded, frozen and
                                  ///< excess_lowered, a partition of
                                  ///< expanded
 std::uint64_t excess_beyond = 0;  ///< of them, those of beyond after the
                                   ///< restart of a stopped repair, if any
 std::uint64_t excess_reexpanded = 0;  ///< reexpansions of HDLPAStar but
                                       ///< the lowering after a raise kept,
                                       ///< not beyond nor aborted
 std::uint64_t excess_lowered = 0;  ///< first expansions of HDLPAStar of a
                                    ///< state, overconsistent and not
                                    ///< beyond, whose g at the end is not
                                    ///< below that of its start
 std::uint64_t heads = 0;         ///< changes that matter of an
                                  ///< incremental search, i.e., their heads
 double head_place = 0;           ///< mean place of the heads between the
                                  ///< start (0) and the goal (7), 0 if none
 std::uint64_t inlined = 0;       ///< expansions of the inline start of
                                  ///< HDLPAStar, not in expanded_by
 std::uint64_t delta = 0;         ///< states whose g differs from the
                                  ///< one before the search
 std::uint64_t waits = 0;         ///< polls of a worker held back by the
                                  ///< window of HDLPAStar
 std::uint64_t locks = 0;         ///< acquisitions of the lock of the
                                  ///< nblock graph of SafePBNF
 std::uint64_t sleeps = 0;        ///< waits of an idle worker on a
                                  ///< condition (SafePBNF) or an event
                                  ///< count (HDAStar), with no spinning
 std::uint64_t dominated = 0;     ///< nodes dropped at their selection
                                  ///< by a dominator [see
                                  ///< DominatingDomain]
 double seconds = 0;              ///< wall-clock time of the search
 std::vector< std::uint64_t > expanded_by;  ///< expansions of each worker
 std::vector< std::uint64_t > stored_by;    ///< nodes stored by each worker
 std::uint64_t bytes = 0;         ///< bytes of the nodes, of CLOSED and of
                                  ///< OPEN at their largest, counted by
                                  ///< AStar and HDAStar [see AStar]: the
                                  ///< sum of the three below
 std::uint64_t bytes_nodes = 0;   ///< of them, those of the nodes
 std::uint64_t bytes_closed = 0;  ///< of them, those of the places of CLOSED
 std::uint64_t bytes_open = 0;    ///< of them, those of OPEN at its largest
 std::uint64_t sent_bytes = 0;    ///< bytes of the nodes sent, counted by
                                  ///< HDAStar
 std::vector< BoundStats > by_bound;  ///< the iterations of IDAStar and
                                     ///< ParallelIDAStar, in order

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the load balance \f$ \mathrm{LB} \f$, the largest over the mean of
 /// the expansions per worker (1 is a perfect balance)

 [[nodiscard]] double load_balance( void ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the load balance on the nodes stored by each worker in stored_by, i.e.,
 /// on the states that it owns, which is the LB of equation (3) of Jinnai
 /// and Fukunaga (JAIR 2017)

 [[nodiscard]] double storage_balance( void ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the communication overhead \f$ \mathrm{CO} \f$, the nodes sent to
 /// another worker over the nodes generated

 [[nodiscard]] double communication_overhead( void ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the search overhead \f$ \mathrm{SO} \f$, the expansions over those,
 /// \p sequential, of the sequential search, minus 1 (0 if sequential is
 /// 0)

 [[nodiscard]] double search_overhead( std::uint64_t sequential ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the counters of a search by one worker: expanded_by and stored_by are
 /// expanded and stored

 void one_worker( void ) {
  expanded_by = { expanded };
  stored_by = { stored };
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// adds the counters of a worker w of a parallel search, which stores
 /// \p kept nodes: expanded, reexpanded, generated and duplicates are
 /// summed, and the worker is appended to expanded_by and stored_by; the
 /// other counters are the search's own

 void add_worker( const SearchStats & w , std::uint64_t kept ) {
  expanded += w.expanded;
  reexpanded += w.reexpanded;
  generated += w.generated;
  duplicates += w.duplicates;
  stored += kept;
  expanded_by.push_back( w.expanded );
  stored_by.push_back( kept );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// adds the counters of an iteration of an iterative-deepening search:
 /// the expansions and the generations are summed, worker by worker, and
 /// the nodes stored are the most of an iteration

 void add_iteration( const SearchStats & it ) {
  expanded += it.expanded;
  reexpanded += it.reexpanded;
  generated += it.generated;
  duplicates += it.duplicates;
  stored = std::max( stored , it.stored );
  expanded_by.resize( it.expanded_by.size() );
  stored_by.resize( it.stored_by.size() );
  for( std::size_t i = 0 ; i < it.expanded_by.size() ; ++i ) {
   expanded_by[ i ] += it.expanded_by[ i ];
   stored_by[ i ] = std::max( stored_by[ i ] , it.stored_by[ i ] );
   }
  }

 };  // end( struct( SearchStats ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// adds to t the counters of the work of s, for a search made of several
/// searches: expanded, reexpanded, generated, duplicates, stored and
/// evaluated

inline void add_counters( SearchStats & t , const SearchStats & s ) {
 t.expanded += s.expanded;
 t.reexpanded += s.reexpanded;
 t.generated += s.generated;
 t.duplicates += s.duplicates;
 t.stored += s.stored;
 t.evaluated += s.evaluated;
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS Solution -----------------------------*/
/*--------------------------------------------------------------------------*/
/// a path from the initial state to a goal, its cost and a bound
/** path.front() is the initial state and path.back() the goal; the path
 * is empty unless status == Status::solved, or Status::node_limit or
 * Status::time_limit after an anytime search has found a goal. bound is a
 * lower bound on the cost \f$ C^* \f$ of an optimal path, which the
 * search has proven: the cost itself when the path is optimal,
 * \f$ \lceil c / w \rceil \f$ (or better) for a path of cost \f$ c \f$
 * found with the weight \f$ w \f$, so that \f$ c / \mathrm{bound} \f$
 * bounds the suboptimality. The anytime searches record in improvements
 * each path that lowers the incumbent, as it is found. */

template< class State , class Cost >
struct Solution {

 /// a path found by an anytime search: its cost, the lower bound on
 /// \f$ C^* \f$ known at that moment, the expansions done so far (by the
 /// worker that found it, in a parallel search) and the time
 //! [bounded-suboptimal-sig-solution]
 struct Improvement {
  Cost cost;                             ///< the cost of the path
  Cost bound;                            ///< the lower bound on C*
  std::uint64_t expanded;                ///< the expansions so far
  double seconds;                        ///< the time since the start
  };

 Status status = Status::unsolvable;     ///< how the search ended
 Cost cost{};                            ///< the cost of the path
 Cost bound{};                           ///< a lower bound on C*
 std::vector< State > path;              ///< the states along the path
 std::vector< Improvement > improvements;  ///< the paths of an anytime
                                           ///< search, by time
 SearchStats stats;                      ///< the counters of the search
 //! [bounded-suboptimal-sig-solution]

 /// true if a path has been found
 [[nodiscard]] bool solved( void ) const noexcept {
  return( status == Status::solved );
  }

 };  // end( struct( Solution ) )

/*--------------------------------------------------------------------------*/
/// the relative tolerance of the comparisons of real costs, by default [see
/// SearchOptions::cost_tolerance]

inline constexpr double real_cost_tolerance = 1e-9;

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS SearchOptions ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the options shared by all the searches

//! [bounded-suboptimal-sig-searchoptions]
struct SearchOptions {

 /// stop with Status::node_limit after storing this many nodes (0 = no
 /// limit); IDAStar bounds the expansions instead and DDDAStar the states
 /// written to its closed files, and in a parallel search the limit holds
 /// for each worker
 std::size_t node_limit = 0;

 /// stop with Status::time_limit after these seconds (0 = no limit),
 /// measured from the start of the search; the clock is read with the node
 /// limit, every 256 of its checks (in a parallel search, of those of each
 /// worker), so that the search may run a little past the limit [see
 /// detail::SearchBudget]; a flag of the caller stops the search in the
 /// same way [see set_stop() of each search]
 double time_limit = 0;

 /// the number of nodes the search is expected to store (0 = unknown): the
 /// closed list is sized for them at the start, at the load 7 / 10 with the
 /// structures of ADS, instead of being grown (and rehashed) as it fills,
 /// by the searches with a closed list of their own (AStar, the
 /// bidirectional and the greedy searches, PWAStar, PASE, EPASE, MPLP,
 /// FarmAStar and most of the others; in HDAStar, TDS, HDGBFS and
 /// HDAStarMPI, the nodes of each worker); not by those with a table per
 /// nblock (SafePBNF, PSDD), in shards (ParallelGreedy) or concurrent
 /// (SPAStar, MQAStar, HDLPAStar, ParallelBidirectional); a search that
 /// stores no more nodes never holds the places of two tables at once
 std::size_t expected_nodes = 0;

 /// the weight \f$ w \geq 1 \f$ of the heuristic: OPEN is ordered by
 /// \f$ f' = g + w h \f$, and the path found costs at most \f$ w C^* \f$
 /// [see Weight]; 1 is A*; the greedy searches take any \f$ w \geq 0 \f$,
 /// infinite (h alone) by default [see GreedyOptions]
 double weight = 1;

 /// with a weight above 1, a closed node reached through a cheaper path is
 /// reopened only if the saving exceeds what the weight allows, instead of
 /// always, which keeps the bound \f$ w C^* \f$ with a consistent
 /// heuristic [see Weight::improves]
 bool drop_duplicates = false;

 /// with a weight above 1, the search goes on after the first goal, the
 /// incumbent pruning the nodes by \f$ f \f$ instead of \f$ f' \f$, until
 /// it proves the incumbent optimal, recording each better path found [see
 /// Solution::improvements]
 bool anytime = false;
 /// if true, the sequential A* keeps the cheapest goal generated so far
 /// and stops as soon as no entry of OPEN has a smaller f [see AStar], and
 /// the greedy searches with eager evaluation return a goal when it is
 /// generated [see GreedyOptions]; with the exhaustive termination [see
 /// tie_gap_abs], AStar, BatchAStar, HDAStar and FarmAStar lower z, and
 /// hence L and the budgets, when they generate a goal; by default the goal
 /// is tested only when a node is selected
 bool goal_at_generation = false;

 /// if true, the sequential A* on a DeferredDomain stores a new state with
 /// the lower bound \f$ \max\{ h_c( s ) , f( u ) - g( s ) \} \f$ of its
 /// heuristic, \f$ u \f$ being its parent and \f$ h_c \f$ the cheap
 /// heuristic [see CheapHeuristicDomain], and computes the heuristic only
 /// when it selects the state, putting it back in OPEN if its key grows:
 /// the lazy A* of Tolpin et al. (IJCAI 2013), which does not evaluate
 /// the states left in OPEN at the end; a cheap value that the Domain marks
 /// exact [see ExactCheapHeuristicDomain] is not computed again
 bool lazy_heuristic = false;

 /// if true, AStar and HDAStar on a BatchHeuristicDomain compute the
 /// heuristic of the new successors of an expansion in one call of
 /// heuristic_batch(), instead of taking the h given with each successor
 /// or computing it for each new state of a DeferredDomain: the states
 /// not in CLOSED, each once, without those cut by their g alone [see
 /// AStar]; HDAStar on a DeferredDomain makes a batch of the new states of
 /// each inbox and of the successors that a worker keeps. The expansions
 /// and the counters are those without the option when the batch gives
 /// the same values; the lazy A* and the other Domains ignore it, and
 /// BatchAStar calls heuristic_batch() in any case
 bool batch_heuristic = false;

 /// the absolute part \f$ \epsilon_a \f$ of the tolerance of the
 /// exhaustive termination of AStar and BatchAStar: with
 /// \f$ B = \min\{ U , z \} \f$, U being upper_bound and z the cost of the
 /// best goal found so far, the search expands every node of
 /// \f$ f \leq B + \epsilon \f$, with
 /// \f$ \epsilon = \epsilon_a + \epsilon_r | B | \f$ (0 if B is infinite),
 /// drops only the nodes of \f$ f > B + \epsilon \f$, strictly, and ends
 /// when OPEN has no node of \f$ f \leq B + \epsilon \f$; the search is
 /// exhaustive if one of tie_gap_abs, tie_gap_rel and upper_bound is not
 /// at its default and bound_mode is BoundMode::enumerate, which gives the
 /// termination of the search as it was
 double tie_gap_abs = 0;

 /// the relative part \f$ \epsilon_r \f$ of the tolerance [see
 /// tie_gap_abs]
 double tie_gap_rel = 0;

 /// an upper bound U on the cost of the paths that matter, e.g., that of a
 /// path the caller already has: with BoundMode::enumerate the exhaustive
 /// search returns a path only if it is cheaper than U, and otherwise ends
 /// with Status::bound_held [see tie_gap_abs]; with BoundMode::prove see
 /// bound_mode
 double upper_bound = std::numeric_limits< double >::infinity();

 /// the meaning of upper_bound; BoundMode::prove, taken by AStar,
 /// BatchAStar, HDAStar and FarmAStar, prunes every node of
 /// \f$ g + h \geq U \f$ (with real costs, of
 /// \f$ g + h \geq U - \tau \max\{ 1 , | U | \} \f$ [see
 /// cost_tolerance]), returns an optimal path if one is cheaper than U,
 /// and otherwise ends with Status::bound_optimal, the path empty and the
 /// cost and the bound U (rounded up with integer costs); it is not
 /// exhaustive, and the tie gaps must be 0 [see TieGapLimit]; an infinite
 /// U prunes nothing
 BoundMode bound_mode = BoundMode::enumerate;

 /// the relative tolerance \f$ \tau \geq 0 \f$ of the comparisons of
 /// real costs: a path of cost g is cheaper than one of cost
 /// \f$ g_{\mathrm{old}} \f$ only if
 /// \f$ g < g_{\mathrm{old}} - \tau \max\{ 1 , | g_{\mathrm{old}} | \} \f$
 /// [see cheaper()], so that two sums of the same edge costs in another
 /// order are a tie; 0 makes any cheaper path win, and the searches whose
 /// options derive from these pass it to every such comparison (with
 /// integer costs it is unused); Weight and TieGapLimit, and hence the
 /// searches that build them, throw std::invalid_argument if it is
 /// negative or not a number
 double cost_tolerance = real_cost_tolerance;

 };  // end( struct( SearchOptions ) )
//! [bounded-suboptimal-sig-searchoptions]

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the parameters of SearchOptions [see Params.h]

template<>
struct params< SearchOptions > {
 using O = SearchOptions;
 static constexpr auto table = std::tuple(
  param( "node_limit" , &O::node_limit , "the most expansions (0: none)" ) ,
  param( "expected_nodes" , &O::expected_nodes ,
         "the nodes expected, to size the tables" ) ,
  param( "weight" , &O::weight , "the weight w of f = g + w h" ) ,
  param( "drop_duplicates" , &O::drop_duplicates ,
         "no reopening of the closed states" ) ,
  param( "anytime" , &O::anytime , "go on after the first goal" ) ,
  param( "goal_at_generation" , &O::goal_at_generation ,
         "a goal is taken when generated" ) ,
  param( "time_limit" , &O::time_limit , "the most seconds (0: none)" ) ,
  param( "lazy_heuristic" , &O::lazy_heuristic ,
         "the heuristic computed at the selection" ) ,
  param( "batch_heuristic" , &O::batch_heuristic ,
         "the heuristic of the successors in one batch" ) ,
  param( "tie_gap_abs" , &O::tie_gap_abs ,
         "the absolute tolerance of the exhaustive termination" ) ,
  param( "tie_gap_rel" , &O::tie_gap_rel ,
         "the relative tolerance of the exhaustive termination" ) ,
  param( "upper_bound" , &O::upper_bound , "the upper bound U on the cost" ) ,
  param( "bound_mode" , &O::bound_mode ,
         "what U means: enumerate or prove" ) ,
  param( "cost_tolerance" , &O::cost_tolerance ,
         "the tolerance of the comparisons of real costs" ) );
 using bases = std::tuple<>;
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the names of the values of BoundMode [see Params.h]

template<>
struct enum_names< BoundMode > {
 static constexpr std::array< std::string_view , 2 > names = {
  "enumerate" , "prove" };
 };

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS SearchBudget ---------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// the limits of a search: the node limit, the time limit and the stop
 /// flag of the caller
 /** exhausted( n ) is true once n reaches the node limit and, every 256
  * calls, once the time limit has passed or the stop flag is set;
  * status() then tells which, Status::node_limit or Status::time_limit.
  * With no time limit and no flag, the call is the test of the node
  * limit alone. A parallel search gives each worker a copy, which counts
  * its own calls. */

 class SearchBudget {

  public:

  /// constructor, taking the node limit and the seconds (0: none), the
  /// flag (nullptr: none) and the clock started with the search, which
  /// must outlive the object

  SearchBudget( std::size_t node_limit , double time_limit ,
                const std::atomic< bool > * stop ,
                const Stopwatch & clock ) noexcept
   : f_nodes( node_limit ) , f_seconds( time_limit ) , f_stop( stop ) ,
     f_clock( & clock ) , f_timed( ( time_limit > 0 ) || stop ) {}

  /// constructor, taking the limits of o

  SearchBudget( const SearchOptions & o , const std::atomic< bool > * stop ,
                const Stopwatch & clock ) noexcept
   : SearchBudget( o.node_limit , o.time_limit , stop , clock ) {}

  /// true if nodes reaches the node limit or, every 256 calls, if the time
  /// is out [see out_of_time()]

  [[nodiscard]] bool exhausted( std::size_t nodes ) noexcept {
   if( f_nodes && ( nodes >= f_nodes ) ) {
    f_status = Status::node_limit;
    return( true );
    }
   return( f_timed && ( ( ++f_calls & 255u ) == 0 ) && out_of_time() );
   }

  /// true if the time limit has passed or the flag is set, read now

  [[nodiscard]] bool out_of_time( void ) noexcept {
   if( ( ( f_seconds > 0 ) && ( f_clock->seconds() >= f_seconds ) ) ||
       ( f_stop && f_stop->load( std::memory_order_relaxed ) ) ) {
    f_status = Status::time_limit;
    return( true );
    }
   return( false );
   }

  /// the limit reached: Status::node_limit or Status::time_limit

  [[nodiscard]] Status status( void ) const noexcept { return( f_status ); }

  private:

  std::size_t f_nodes;                    ///< the node limit, or 0
  double f_seconds;                       ///< the time limit, or 0
  const std::atomic< bool > * f_stop;     ///< the flag, or nullptr
  const Stopwatch * f_clock;              ///< the clock of the search
  bool f_timed;                           ///< a time limit or a flag
  unsigned f_calls = 0;                   ///< the calls, modulo 2^32
  Status f_status = Status::node_limit;   ///< the limit reached

  };  // end( class( SearchBudget ) )

 /// true if s is Status::node_limit or Status::time_limit, the ends of a
 /// search stopped by its budget
 [[nodiscard]] constexpr bool at_limit( Status s ) noexcept {
  return( ( s == Status::node_limit ) || ( s == Status::time_limit ) );
  }

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Solution */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File Solution.h ---------------------------*/
/*--------------------------------------------------------------------------*/
