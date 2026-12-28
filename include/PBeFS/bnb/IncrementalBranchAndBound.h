/*--------------------------------------------------------------------------*/
/*-------------------- File IncrementalBranchAndBound.h --------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for IncrementalBranchAndBound, the Branch-and-Bound (B&B) of
 * a problem whose data change between two searches, which keeps the leaves
 * of the tree that its searches explore and, after a batch of typed
 * modifications [see BBModifications.h], searches again only the subtrees
 * that the batch reopens, with any of the schemes of the core [see
 * BranchAndBoundScheme.h].
 *
 * The kept tree \f$ T \f$ is the set of the leaves of the searches made so
 * far, each with its bound, its kind and its feasible value [see BBLeaf],
 * whose subsets cover the whole set; the incumbent is kept with the node
 * at which it was found. The re-solve after a batch \f$ B \f$ is the
 * following, with the procedure PRUNABLE of the sequential search [see
 * BranchAndBound.h], in the minimization, \f$ \beta( l ) \f$ and
 * \f$ \nu( l ) \f$ being the bound and the feasible value of the leaf
 * \f$ l \f$ (\f$ +\infty \f$ if it has none) and \f$ p \f$ the number of
 * workers:
 *
 * \code{.unparsed}
 *  1  procedure RESOLVE(B)
 *  2     (z₀, n₀) ← the incumbent that the events of B leave
 *  3     in parallel, on each worker i = 0, ..., p − 1 do
 *  4        for each leaf l of the part i of T do
 *  5           apply the events of B to l, in their order
 *  6           if ν(l) < z₀ then (z₀, n₀) ← (ν(l), l)  ▷ reduced at the end
 *  7     in parallel, on each worker i = 0, ..., p − 1 do
 *  8        for each leaf l of the part i of T do
 *  9           if l is infeasible or PRUNABLE(β(l)) with z₀ then C ← C ∪ {l}
 * 10           else S ← S ∪ {l}
 * 11     if |S| > ρ E then S ← {root};  C ← ∅          ▷ the restart
 * 12     s ← the search of the scheme from S, with the incumbent z₀
 * 13     T ← C ∪ the leaves of s;  if S = {root} then E ← its evaluations
 * 14     (z, n) ← the incumbent of s if it improved on z₀, else (z₀, n₀)
 * 15     return z, n and the bound min(z, the least bound of s and of C)
 *             (an infeasible leaf of C counting with the bound +∞)
 * \endcode
 *
 * Line 5 is the rule of each event on a leaf [see BBModifications.h], and
 * the search at line 12 is evaluated only on the subtrees of S, the leaves
 * of C staying closed, unless S has more leaves than ρ times the nodes E
 * evaluated by the last search from the root [see set_restart()], in which
 * case line 11 restarts from the root with the incumbent z₀ (the test of
 * line 11 is that of a recompute policy of ADS, by default
 * ADS::EffectsPolicy< BBRestartPolicy >, which decides as BBRestartPolicy
 * with the union of the effects of the batch at hand, and which
 * set_policy() replaces); with BBRepair::per_batch, line 5 is
 * instead the rule of Proposition 13.24 of the manual applied to the whole
 * batch (the bounds and the infeasible leaves all kept after a batch of
 * restrictions, all forgotten otherwise), line 6 is skipped and there is
 * no restart, which is what a caller of solve( seeds ) does by hand.
 * Under the assumptions of the manual, the value and the bound returned
 * are those of a search from the root of the new problem (Theorem 13.27 of
 * the manual), and the kept tree satisfies the same assumptions for the
 * next batch. The first search is from the
 * root, with the incumbent of the options if any.
 *
 * Only the mode optimize is supported [see BBMode], with any selection,
 * tolerance and limit: a search stopped by a limit leaves its open nodes in
 * the kept tree, and the next re-solve goes on from them. The tests and the
 * callables of the events are called by the workers of the repair at the
 * same time, on different nodes. If a search throws, the kept tree and the
 * incumbent are lost, and the next solve() searches from the root; if an
 * evaluation fails [see BasicEvaluation::error], solve() returns the
 * Solution of BBStatus::aborted, with the incumbent found so far, and the
 * kept tree is lost in the same way.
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

#ifndef __PBeFS_IncrementalBranchAndBound
 #define __PBeFS_IncrementalBranchAndBound
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <cstddef>

#include <cstdint>

#include <initializer_list>

#include <iterator>

#include <optional>

#include <stdexcept>

#include <utility>

#include <vector>

#include "ADS/Portable.h"

#include "PBeFS/bnb/BBModifications.h"

#include "PBeFS/bnb/BranchAndBoundScheme.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/// how the events of a batch act on the kept tree

//! [branch-and-bound-sig-incremental]
enum class BBRepair {
 per_leaf ,     ///< the rule of each event on each leaf it affects
 per_batch      ///< the rule of Proposition 13.24 on the whole tree
 };

/// the counters of the repair of the kept tree before a re-solve
struct BBRepairStats {
 std::uint64_t events = 0;     ///< events told
 std::uint64_t merged = 0;     ///< ... dropped or merged by the coalescing
 std::uint64_t leaves = 0;     ///< leaves of the kept tree
 std::uint64_t seeds = 0;      ///< ... given back to the search
 std::uint64_t closed = 0;     ///< ... kept closed
 std::uint64_t corrected = 0;  ///< bounds moved by a correction
 std::uint64_t lost = 0;       ///< bounds made unknown
 std::uint64_t reopened = 0;   ///< infeasible leaves reopened
 std::uint64_t dropped = 0;    ///< feasible values dropped
 bool kept = false;            ///< the incumbent survived the batch
 bool from_leaf = false;       ///< the first incumbent is a leaf's value
 bool restarted = false;       ///< the search was from the root
 };
//! [branch-and-bound-sig-incremental]

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the restart of a re-solve, a recompute policy of ADS [see
/// ADS::ReoptPolicy]: from the root when the leaves to give back, the
/// events of the statistics, are more than rho times the nodes evaluated
/// by the last search from the root, their size; 0 never restarts

struct BBRestartPolicy {
 double rho = 1;                ///< the leaves per node of the root search

 /// whether to search from the root
 [[nodiscard]] bool scratch( const ADS::ReoptStats & s ) const {
  return( ( rho > 0 ) &&
          ( double( s.events ) > rho * double( std::max< std::size_t >(
                                                s.size , 1 ) ) ) );
  }

 /// never: a search is not stopped
 [[nodiscard]] bool abandon( const ADS::ReoptStats & , double ) const {
  return( false );
  }

 /// nothing: the policy keeps no history
 void record( int , double ) const {}
 };

/*--------------------------------------------------------------------------*/
/*-------------------- CLASS IncrementalBranchAndBound ---------------------*/
/*--------------------------------------------------------------------------*/
/// the B&B of a problem whose data change, repairing the tree it keeps
/** The problem must outlive the object, and the caller changes its data
 * between two calls of solve(), telling each change by on() [see
 * BBModifications.h], or attaching the object to the subject of ADS of the
 * problem, whose setters then tell it (e.g., kp.subject().attach( inc )
 * for a BasicKnapsack< double , ADS::Dynamic<> > kp): the first solve()
 * searches from the root, and each
 * of the next ones repairs the kept tree by the events told since the last
 * one and searches the subtrees that the repair reopens, by the scheme
 * given [see BBScheme] on the Executor (whose workers also run the repair).
 * The options are those of the searches, with keep_frontier set and
 * keep_open_only cleared, and their incumbent is used by the first search
 * only. Observer is called at the events of each search [see
 * SearchObserver.h and parallel_branch_and_bound()]: those of a search
 * after a repair start from the subtrees that it reopens. */

template< BranchAndBound P , ConcurrentExecutor Executor = ADS::ThreadPool ,
          class Observer = NullObserver ,
          ADS::ReoptPolicy Policy = ADS::EffectsPolicy< BBRestartPolicy > >
class IncrementalBranchAndBound {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using Node = typename P::node_type;            ///< the node type
 using Value = bb_value_t< P >;                 ///< the value type
 using Options = BasicParallelBBOptions< Value >; ///< the options
 using Leaf = BBLeaf< Node , Value >;           ///< the leaf type
 using SolutionT = BBSolution< Node , Value >;  ///< the solution type
 using Modification = BBModification< Node , Value >;  ///< an event

 using RegionRestricted = BBRegionRestricted< Node , Value >;
 using RegionEnlarged = BBRegionEnlarged< Node , Value >;
 using ObjectiveChanged = BBObjectiveChanged< Node , Value >;
 using BoundsInvalidated = BBBoundsInvalidated< Node , Value >;
 using IncumbentInvalidated = BBIncumbentInvalidated;
 using IncumbentRevalued = BBIncumbentRevalued< Value >;
 using NodesUpdated = BBNodesUpdated< Node >;

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the problem (which must outlive the object), the
 /// options, the scheme of the searches and the repair; throws
 /// std::invalid_argument if the mode of the options is not optimize, or
 /// if rel_gap is above 1

 explicit IncrementalBranchAndBound( const P & problem ,
                                     const Options & options = {} ,
                                     BBScheme scheme = BBScheme::sequential ,
                                     BBRepair repair = BBRepair::per_leaf )
  : f_p( problem ) , f_options( options ) , f_scheme( scheme ) ,
    f_repair( repair ) {
  if( f_options.mode != BBMode::optimize )
   throw( std::invalid_argument( "IncrementalBranchAndBound: only the mode "
                                 "optimize" ) );
  detail::bb_check_options( f_options , "IncrementalBranchAndBound" );
  f_options.normalize();
  f_options.keep_frontier = true;
  f_options.keep_open_only = false;
  }

/*------------------------- OTHER INITIALIZATIONS --------------------------*/
 /// sets the Executor that runs the workers of the repair and those of
 /// the searches (and of their race), which must outlive the object and
 /// have as many threads as they [see parallel_branch_and_bound()];
 /// without it, a repair or a search on several workers builds one

 void set_executor( Executor & ex ) noexcept { f_ex = &ex; }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the observer of the searches, which must outlive them

 void set_observer( Observer & o ) noexcept { f_obs.set( o ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the threshold of the restart: with BBRepair::per_leaf, the search
 /// after a repair is from the root (with the incumbent of the repair) when
 /// the leaves to give back are more than r times the nodes evaluated by
 /// the last search from the root, which evaluates each of them at least
 /// once if their bound is unknown; 0 never restarts, and 1 is the default

 void set_restart( double r ) noexcept requires requires { Policy::rho; } {
  f_policy.rho = r;
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the recompute policy of the re-solves, which decides the restart
 /// from the root with BBRepair::per_leaf [see BBRestartPolicy]

 void set_policy( const Policy & p ) { f_policy = p; }

 /// the recompute policy

 [[nodiscard]] Policy & policy( void ) noexcept { return( f_policy ); }

/*-------------------------------- TELLING ---------------------------------*/
 /// tells the modification e of the data of the problem, which acts at the
 /// next solve()

 void on( Modification e ) {
  if( std::holds_alternative< ADS::mod::Rebuilt >( e ) )
   restart();
  else
   f_batch.told( std::move( e ) );
  }

 /// anything of the problem may have changed: the kept tree and the events
 /// told are dropped, and the next solve() searches from the root

 void on( const ADS::mod::Rebuilt & ) noexcept {
  f_solved = false;
  f_batch.clear();
  }

 /// on( ADS::mod::Rebuilt{} )

 void restart( void ) noexcept { on( ADS::mod::Rebuilt{} ); }

 /// tells the event e, as an observer of a subject of ADS whose events
 /// are BBModifications [see ADS::mod::SubjectMember]: it acts at the next
 /// solve(), which searches from the root if it could not be kept

 template< class E >
  requires( ADS::mod::contains_v< E , BBModifications< Node , Value > > &&
            ! std::is_same_v< E , ADS::mod::Rebuilt > )
 void on( const E & e ) noexcept {
  try {
   f_batch.told( Modification( e ) );
   }
  catch( ... ) {                      // the tree is lost: from the root
   f_solved = false;
   f_batch.clear();
   }
  }

/*-------------------------------- SOLVING ---------------------------------*/
 /// searches from the root the first time, and after that repairs the kept
 /// tree by the events told and searches the subtrees it reopens; returns
 /// the Solution of the whole problem, whose frontier is empty (the leaves
 /// stay in the object)

 [[nodiscard]] SolutionT solve( void ) {
  using Tr = BBValueTraits< Value >;
  const Value inf = Tr::infinity();
  f_rs = BBRepairStats{};
  std::vector< Leaf > closed;
  std::optional< std::vector< Leaf > > seeds;
  Value z0 = inf;
  std::optional< Node > n0;
  Value low = inf;                    // the least bound of the closed leaves
  Options o = f_options;
  if( f_solved ) {
   seeds.emplace();
   repair( *seeds , closed , z0 , n0 , low );
   o.incumbent.reset();
   if( Tr::finite( z0 ) )
    o.incumbent = detail::bb_signed< P >( z0 );
   ADS::ReoptStats rs;
   rs.events = seeds->size();
   rs.size = std::size_t( f_root );
   rs.effects = f_batch.effects();
   rs.byEffect = f_batch.by_effect();
   if( ( f_repair == BBRepair::per_leaf ) && f_policy.scratch( rs ) ) {
    seeds.reset();                    // from the root, with z0
    closed.clear();
    low = inf;
    f_rs.restarted = true;
    }
   }
  else
   if( o.incumbent )
    z0 = detail::bb_signed< P >( *o.incumbent );

  const bool seeds_given = seeds.has_value();
  SolutionT sol;
  try {
   sol = parallel_branch_and_bound< P , Executor , Observer >(
          f_p , f_scheme , o , std::move( seeds ) , nullptr ,
          & f_obs.get( "IncrementalBranchAndBound" ) , f_ex );
   }
  catch( ... ) {                      // the tree is lost: from the root
   f_solved = false;
   f_batch = BBBatch< P >{};
   throw;
   }
  if( sol.status == BBStatus::aborted ) {   // the tree is lost: from the
   f_solved = false;                        // root
   f_batch = BBBatch< P >{};
   v_tree.clear();
   sol.frontier.clear();
   if( ! sol.node && n0 ) {
    sol.node = std::move( n0 );
    sol.value = detail::bb_signed< P >( z0 );
    }
   return( sol );
   }
  f_solved = true;
  if( ! seeds_given )
   f_root = std::max< std::uint64_t >( sol.stats.evaluated , 1 );
  if( seeds_given || f_rs.restarted )
   f_policy.record( seeds_given ? ADS::Reopt::WARM : ADS::Reopt::SCRATCH ,
                    double( sol.stats.evaluated ) );

  // the new tree: the closed leaves and those of the search
  v_tree = std::move( closed );
  v_tree.reserve( v_tree.size() + sol.frontier.size() );
  for( auto & l : sol.frontier ) {
   l.bound = detail::bb_signed< P >( l.bound );
   if( Tr::finite( l.value ) )
    l.value = detail::bb_signed< P >( l.value );
   v_tree.push_back( std::move( l ) );
   }
  sol.frontier.clear();

  // the incumbent: that of the search if it improved, else the first one
  if( ! sol.node ) {
   sol.node = std::move( n0 );
   if( Tr::finite( z0 ) )
    sol.value = detail::bb_signed< P >( z0 );
   }
  const Value z = sol.feasible() ? detail::bb_signed< P >( sol.value ) : inf;
  const Value lb = std::min( { detail::bb_signed< P >( sol.bound ) , low ,
                               z } );
  sol.bound = detail::bb_signed< P >( lb );
  sol.gap = Tr::finite( z ) && Tr::finite( lb ) ? Value( z - lb ) : inf;
  f_batch.set_incumbent( z , sol.node );
  f_batch.clear();
  return( sol );
  }

/*-------------------------------- READING ---------------------------------*/
 /// the counters of the last repair

 [[nodiscard]] const BBRepairStats & repair_stats( void ) const noexcept {
  return( f_rs );
  }

 /// the node of the incumbent, brought up to date by the NodesUpdated
 /// told since the last solve(), e.g., to tell its new value [see
 /// BBIncumbentRevalued]

 [[nodiscard]] const std::optional< Node > & incumbent_node( void ) const
  noexcept { return( f_batch.incumbent_node() ); }

 /// the number of the leaves of the kept tree

 [[nodiscard]] std::size_t size( void ) const noexcept {
  return( v_tree.size() );
  }

 /// the leaves of the kept tree, their bounds and feasible values in the
 /// sense of a minimization (those of a maximization negated), as the
 /// last solve() left them

 [[nodiscard]] const std::vector< Leaf > & leaves( void ) const noexcept {
  return( v_tree );
  }

 /// the events told since the last solve(), after the coalescing

 [[nodiscard]] std::size_t pending( void ) const noexcept {
  return( f_batch.events().size() );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 // what a worker of the repair finds in its part of the tree
 struct Part {
  BBRepairStats st;
  Value best = BBValueTraits< Value >::infinity();  // the least value
  std::size_t at = 0;                               // ... of this leaf
  Value low = BBValueTraits< Value >::infinity();   // of the closed ones
  std::vector< Leaf > seeds , closed;
  };

 // runs f( i ) on the workers i = 0, ..., p - 1, inline if p = 1
 template< class F >
 void each( unsigned p , F && f ) {
  if( p == 1 )
   f( 0u );
  else
   run_workers( f_ex , p , std::forward< F >( f ) );
  }

 // the repair of the tree by the batch (lines 2 to 10 of RESOLVE): the
 // seeds (in the sense of the problem), the closed leaves, the first
 // incumbent z0 and its node n0, and the least bound low of the closed
 // leaves that are not infeasible
 void repair( std::vector< Leaf > & seeds , std::vector< Leaf > & closed ,
              Value & z0 , std::optional< Node > & n0 , Value & low ) {
  using Tr = BBValueTraits< Value >;
  const std::size_t n = v_tree.size();
  const unsigned p = unsigned( std::max< std::size_t >( 1 , std::min<
                                std::size_t >( f_options.threads , n ) ) );
  std::vector< Part > part( p );
  const auto from = [ & ]( unsigned i ) { return( n * i / p ); };
  const bool leafwise = f_repair == BBRepair::per_leaf;
  const bool restricting = f_batch.restricting();
  const bool objective = f_batch.changes_objective();
  static_cast< void >( f_batch.events() );  // coalesced here, read below

  each( p , [ & ]( unsigned i ) {
   Part & x = part[ i ];
   for( std::size_t k = from( i ) ; k < from( i + 1 ) ; ++k ) {
    Leaf & l = v_tree[ k ];
    if( leafwise ) {
     const auto f = f_batch.apply( l );
     x.st.corrected += f.corrected;
     x.st.lost += f.lost;
     x.st.reopened += f.reopened;
     x.st.dropped += f.dropped;
     if( Tr::finite( l.value ) && ( l.value < x.best ) ) {
      x.best = l.value;
      x.at = k;
      }
     continue;
     }
    f_batch.update( l );
    if( restricting ) {          // the bounds kept, the values changed
     if( objective && Tr::finite( l.value ) ) {
      l.value = Tr::none();
      ++x.st.dropped;
      }
     continue;
     }
    if( l.kind == BBLeafKind::infeasible ) {
     l.kind = BBLeafKind::open;
     ++x.st.reopened;
     }
    if( l.bound != - Tr::infinity() ) {
     l.bound = - Tr::infinity();
     ++x.st.lost;
     }
    }
   } );

  z0 = f_batch.incumbent();
  n0 = f_batch.incumbent_node();
  f_rs.kept = Tr::finite( z0 );
  for( const Part & x : part )
   if( x.best < z0 ) {
    z0 = x.best;
    n0 = v_tree[ x.at ].node;
    f_rs.from_leaf = true;
    }

  each( p , [ & ]( unsigned i ) {
   Part & x = part[ i ];
   for( std::size_t k = from( i ) ; k < from( i + 1 ) ; ++k ) {
    Leaf & l = v_tree[ k ];
    if( ( l.kind == BBLeafKind::infeasible ) ||
        detail::bb_prunable< P >( l.bound , z0 , f_options ) ) {
     if( l.kind != BBLeafKind::infeasible )
      x.low = std::min( x.low , l.bound );
     x.closed.push_back( std::move( l ) );
     continue;
     }
    l.bound = detail::bb_signed< P >( l.bound );
    if( Tr::finite( l.value ) )
     l.value = detail::bb_signed< P >( l.value );
    x.seeds.push_back( std::move( l ) );
    }
   } );

  f_rs.events = f_batch.told_count();
  f_rs.merged = f_batch.told_count() - f_batch.events().size();
  f_rs.leaves = n;
  for( Part & x : part ) {
   f_rs.corrected += x.st.corrected;
   f_rs.lost += x.st.lost;
   f_rs.reopened += x.st.reopened;
   f_rs.dropped += x.st.dropped;
   f_rs.seeds += x.seeds.size();
   f_rs.closed += x.closed.size();
   low = std::min( low , x.low );
   std::move( x.seeds.begin() , x.seeds.end() ,
              std::back_inserter( seeds ) );
   std::move( x.closed.begin() , x.closed.end() ,
              std::back_inserter( closed ) );
   }
  v_tree.clear();
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const P & f_p;                                 ///< the problem
 Options f_options;                             ///< the options
 BBScheme f_scheme;                             ///< the scheme
 BBRepair f_repair;                             ///< the repair
 Executor * f_ex = nullptr;                     ///< given, or nullptr
 ADS_NO_UNIQUE_ADDRESS ObserverSlot< Observer > f_obs;  ///< the observer
 Policy f_policy;                                ///< of the restart
 std::uint64_t f_root = 1;    ///< evaluated by the last search from the root
 bool f_solved = false;                         ///< a tree is kept
 std::vector< Leaf > v_tree;    ///< the kept tree, in the minimization
 BBBatch< P > f_batch;                          ///< the events told
 BBRepairStats f_rs;                            ///< of the last repair

 };  // end( class( IncrementalBranchAndBound ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_IncrementalBranchAndBound */

/*--------------------------------------------------------------------------*/
/*------------------ End File IncrementalBranchAndBound.h ------------------*/
/*--------------------------------------------------------------------------*/
