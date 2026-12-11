/*--------------------------------------------------------------------------*/
/*---------------------- File RacingBranchAndBound.h -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the racing ramp-up of the Branch-and-Bound (B&B): several
 * settings search the tree from the root at the same time, each with a
 * budget of nodes, sharing their incumbents, and the search goes on, by any
 * of the parallel schemes, from the open nodes of the one whose bound is the
 * best, i.e., the tree of the winner is kept, as in the racing ramp-up of
 * the Ubiquity Generator of Shinano et al. (2016). The problem, the options
 * and the Solution are those of BranchAndBound.h and
 * ParallelBranchAndBound.h, and the design is discussed in
 * docs/branch-and-bound.md.
 *
 * The ramp-up is the following, with the notation of the page "Parallel
 * branch-and-bound" of the documentation and the procedures of the
 * sequential search [see BranchAndBound.h]; \f$ s_k \f$ is the setting
 * \f$ k \f$ of BasicParallelBBOptions::race and \f$ N \f$ the budget of
 * nodes of a racer:
 *
 * \code{.unparsed}
 *  1  procedure RACE(R)
 *  2     in parallel, for each setting k do
 *  3        S_k ← B&B(R) with the selection of s_k, the evaluator of the
 *              worker k, at most N evaluations, pruning by the best
 *              incumbent of all the racers, and keeping its open leaves
 *  4     if some S_k ended without a limit then return the first of them
 *  5     w ← the k of the best bound of S_k, the fewest open leaves on ties
 *  6     z ← the best value of all the S_k
 *  7     S ← the scheme from the open leaves of S_w, with the incumbent z
 *  8     return S, its bound lowered by the closed leaves of S_w
 * \endcode
 *
 * The search is correct since the open and the closed leaves of S_w cover
 * R, and each closed one was pruned by an incumbent not better than z; the
 * racers that lose give only their incumbents. Racing pays when the
 * settings differ much in how early they find a good incumbent or how fast
 * they raise the bound, which is typical of the first nodes of a B&B, when
 * there are fewer open nodes than workers; the counters of the Solution
 * include the evaluations of all the racers. In the mode enumerate there is
 * nothing to race, and the scheme starts from R at once.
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

#ifndef __PBeFS_RacingBranchAndBound
 #define __PBeFS_RacingBranchAndBound
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <exception>

#include <mutex>

#include <optional>

#include <utility>

#include <variant>

#include <vector>

#include "PBeFS/bnb/ParallelBranchAndBound.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the B&B of the problem started by a race of the settings of o.race,
/// which goes on by search( problem , options , starts ), e.g., a call of
/// parallel_branch_and_bound() with a scheme, from the open leaves of the
/// winner, with the incumbent of all the racers in the options
/** The racer k runs BranchAndBoundSearch with the evaluator of the worker k
 * and the options o, but for the selection, the dive and prune_level of
 * o.race[ k ] and at most o.race_nodes evaluations (100 times the workers
 * if 0, and no more than o.node_limit), with the time limit of o; search
 * gets o without the race, with the incumbent of the race and what is left
 * of the node limit and of the time limit (at least 1e-9 seconds, so a race
 * that used up the time leaves the scheme no time). The racers run at once
 * on the Executor ex, if given, and on one of as many threads as there are
 * settings otherwise; ex must have at least that many threads, or the call
 * throws std::invalid_argument, and the caller may pass it on to search
 * (as parallel_branch_and_bound() does), so that the threads of a race and
 * of the search after it are started once. A failed evaluation of a racer
 * [see BasicEvaluation::error] stops the others at their next extraction,
 * and the search ends there, with BBStatus::aborted, the failure of the
 * first racer that had one, the incumbent of all the racers and the bound
 * of that racer, which is not proven. */

template< BranchAndBound P , ADS::WorkerExecutor Executor = ADS::ThreadPool ,
          class Search >
[[nodiscard]] BBSolution< typename P::node_type , bb_value_t< P > >
 racing_branch_and_bound( const P & problem ,
                          const BasicParallelBBOptions< bb_value_t< P > > & o ,
                          Search && search ,
                          std::optional< std::vector< BBLeaf<
                           typename P::node_type , bb_value_t< P > > > >
                           seeds = std::nullopt ,
                          Executor * ex = nullptr )
{
 using Node = typename P::node_type;
 using V = bb_value_t< P >;
 using Tr = BBValueTraits< V >;
 using Leaf = BBLeaf< Node , V >;
 using SolutionT = BBSolution< Node , V >;

 BasicParallelBBOptions< V > rest = o;
 rest.race.clear();
 if( o.race.empty() || ( o.mode == BBMode::enumerate ) ) {
  std::vector< Leaf > from;
  if( seeds )
   from = std::move( *seeds );
  else
   from.push_back( Leaf{ problem.root() ,
                         detail::bb_signed< P >( - Tr::infinity() ) , 0 ,
                         BBLeafKind::open } );
  return( search( problem , rest , std::move( from ) ) );
  }
 Stopwatch clock;
 const unsigned k = unsigned( o.race.size() );
 const std::size_t budget = o.race_nodes ? o.race_nodes :
                            100 * std::size_t( o.threads ? o.threads : 1 );
 detail::bb_check_executor( ex , k , "racing_branch_and_bound" );

 // the racers, pruning by the best incumbent of all of them
 BBIncumbent< std::monostate , V > best( o.incumbent ?
                                         detail::bb_signed< P >(
                                          *o.incumbent ) :
                                         Tr::infinity() );
 std::vector< std::optional< SolutionT > > out( k );
 std::exception_ptr error;
 std::mutex m;
 std::atomic< bool > failed{ false };   // the others end at an extraction
 std::atomic< bool > halt{ false };     // ... and after a failed evaluation
 struct Failed {};
 run_workers( ex , k , [ & ]( unsigned i ) {
  try {
   BasicBBOptions< V > ro = o;
   ro.selection = o.race[ i ].selection;
   ro.plunge_gap = o.race[ i ].plunge_gap;
   ro.prune_level = o.race[ i ].prune_level;
   ro.node_limit = budget;
   if( o.node_limit )
    ro.node_limit = std::min( budget , std::size_t( o.node_limit ) );
   ro.keep_frontier = true;
   ro.keep_open_only = ! ( o.keep_frontier && ! o.keep_open_only );
   ro.on_bound = nullptr;              // a racer leaves out the others
   ro.on_incumbent = [ & ]( V v ) {
    ( void ) best.template improve< P >( detail::bb_signed< P >( v ) ,
                                         std::monostate() , o );
    };
   ro.shared_incumbent = [ & ] {
    if( failed.load( std::memory_order_relaxed ) )
     throw( Failed() );
    return( detail::bb_signed< P >( best.value() ) );
    };
   std::vector< Leaf > from;
   if( seeds )
    from = *seeds;
   else
    from.push_back( Leaf{ problem.root() ,
                          detail::bb_signed< P >( - Tr::infinity() ) , 0 ,
                          BBLeafKind::open } );
   BranchAndBoundSearch< P > b( problem , ro , i );
   b.set_stop( & halt );
   out[ i ] = b.solve( std::move( from ) );
   if( out[ i ]->error )
    halt.store( true , std::memory_order_relaxed );
   }
  catch( ... ) {
   std::lock_guard< std::mutex > guard( m );
   if( ! error )
    error = std::current_exception();
   failed.store( true , std::memory_order_relaxed );
   }
  } );
 if( error )
  std::rethrow_exception( error );

 // the winner: the first racer that ended without a limit (of nodes or of
 // time), else the best bound among those stopped by a limit, the fewest
 // open leaves on ties; the incumbent: the best of all
 const auto ended = []( const SolutionT & s ) {
  return( ( s.status != BBStatus::node_limit ) &&
          ( s.status != BBStatus::time_limit ) );
  };
 BBStats st;
 std::size_t w = k;
 for( std::size_t i = 0 ; i < k ; ++i ) {
  const SolutionT & s = *out[ i ];
  detail::bb_add_counters( st , s.stats );
  if( ended( s ) ) {
   if( ( w == k ) || ! ended( *out[ w ] ) )
    w = i;
   continue;
   }
  if( w == k )
   w = i;
  else
   if( ! ended( *out[ w ] ) ) {
    const V bi = detail::bb_signed< P >( s.bound );
    const V bw = detail::bb_signed< P >( out[ w ]->bound );
    if( ( bi > bw ) || ( ( bi == bw ) && ( s.frontier.size() <
                                           out[ w ]->frontier.size() ) ) )
     w = i;
    }
  }
 V z = o.incumbent ? detail::bb_signed< P >( *o.incumbent ) : Tr::infinity();
 std::optional< Node > zn;
 for( std::size_t i = 0 ; i < k ; ++i )
  if( out[ i ]->node && ( detail::bb_signed< P >( out[ i ]->value ) < z ) ) {
   z = detail::bb_signed< P >( out[ i ]->value );
   zn = out[ i ]->node;
   }

 // a failed evaluation: the incumbent of the race, and the rest of the
 // first racer that failed
 for( std::size_t i = 0 ; i < k ; ++i ) {
  SolutionT & s = *out[ i ];
  if( ! s.error )
   continue;
  SolutionT sol;
  sol.node = std::move( zn );
  if( Tr::finite( z ) )
   sol.value = detail::bb_signed< P >( z );
  const V lb = std::min( z , detail::bb_signed< P >( s.bound ) );
  sol.bound = detail::bb_signed< P >( lb );
  sol.gap = Tr::finite( z ) && Tr::finite( lb ) ? V( z - lb )
                                               : Tr::infinity();
  sol.closed_bound = s.closed_bound;
  if( o.keep_frontier )
   sol.frontier = std::move( s.frontier );
  detail::bb_set_abort( sol , std::move( s.error ) );
  sol.stats = std::move( st );
  sol.stats.seconds = clock.seconds();
  return( sol );
  }

 // the scheme, from the open leaves of the winner, unless it ended; its
 // closed leaves are leaves of the search
 SolutionT & win = *out[ w ];
 std::vector< Leaf > open , closed;
 for( Leaf & l : win.frontier )
  ( l.kind == BBLeafKind::open ? open : closed ).push_back( std::move( l ) );
 const V wclosed = detail::bb_signed< P >( win.closed_bound );
 if( Tr::finite( z ) )
  rest.incumbent = detail::bb_signed< P >( z );
 if( o.node_limit )
  rest.node_limit = st.evaluated >= o.node_limit ? 1 :
                    o.node_limit - std::size_t( st.evaluated );
 if( o.time_limit > 0 )
  rest.time_limit = std::max( 1e-9 , o.time_limit - clock.seconds() );
 detail::BBBoundReport< V > rep;        // the bounds of on_bound, lowered
 if( o.on_bound )                       // by the closed leaves of the race
  rest.on_bound = [ & ]( V v ) {
   rep.template offer< P >( std::min( detail::bb_signed< P >( v ) ,
                                      wclosed ) , o.on_bound );
   };
 SolutionT sol;
 if( open.empty() ) {
  sol.status = detail::bb_status< P >( z , o );
  if( Tr::finite( z ) )
   sol.value = detail::bb_signed< P >( z );
  sol.bound = detail::bb_signed< P >( z );
  sol.closed_bound = detail::bb_signed< P >( Tr::infinity() );
  }
 else
  sol = search( problem , rest , std::move( open ) );

 // the node of the incumbent of the race if the scheme found none better
 // (its value is then that of the race), and the bound lowered by the
 // closed leaves of the winner
 if( ! sol.node && zn )
  sol.node = std::move( zn );
 const V sz = sol.feasible() ? detail::bb_signed< P >( sol.value )
                             : Tr::infinity();
 const V lb = std::min( std::min( wclosed , sz ) ,
                        detail::bb_signed< P >( sol.bound ) );
 sol.bound = detail::bb_signed< P >( lb );
 sol.closed_bound = detail::bb_signed< P >( std::min(
                     detail::bb_signed< P >( sol.closed_bound ) , wclosed ) );
 sol.gap = Tr::finite( sz ) && Tr::finite( lb ) ? V( sz - lb )
                                               : Tr::infinity();
 if( o.keep_frontier )
  sol.frontier.insert( sol.frontier.end() ,
                       std::make_move_iterator( closed.begin() ) ,
                       std::make_move_iterator( closed.end() ) );
 if( sol.bound_proven() )
  rep.template offer< P >( lb , o.on_bound );
 detail::bb_add_counters( st , sol.stats );
 st.evaluated_by = std::move( sol.stats.evaluated_by );
 st.max_open = std::max( st.max_open , sol.stats.max_open );
 sol.stats = std::move( st );
 sol.stats.seconds = clock.seconds();
 return( sol );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_RacingBranchAndBound */

/*--------------------------------------------------------------------------*/
/*-------------------- End File RacingBranchAndBound.h ---------------------*/
/*--------------------------------------------------------------------------*/
