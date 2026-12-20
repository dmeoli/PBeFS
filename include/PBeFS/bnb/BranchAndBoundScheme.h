/*--------------------------------------------------------------------------*/
/*---------------------- File BranchAndBoundScheme.h -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the choice of the Branch-and-Bound (B&B) by its scheme:
 * BBScheme names the searches of the core of PBeFS, bb_scheme() reads it
 * from its name (e.g., from a file of parameters), with_scheme() builds
 * the search of a scheme and passes it to a continuation, and
 * parallel_branch_and_bound() runs it on a runtime, so that a caller
 * chooses the search by a value rather than by a type. The master-worker farm and the B&B over MPI, which build their
 * workers and their channels themselves, are not among them, and they are
 * used by their own classes [see FarmBranchAndBound.h and
 * MPIBranchAndBound.h].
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

#ifndef __PBeFS_BranchAndBoundScheme
 #define __PBeFS_BranchAndBoundScheme
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <array>

#include <optional>

#include <stdexcept>

#include <string>

#include <string_view>

#include <type_traits>

#include <utility>

#include <vector>

#include "PBeFS/bnb/AffinityBranchAndBound.h"

#include "PBeFS/bnb/DeterministicBranchAndBound.h"

#include "PBeFS/bnb/MultiQueueBranchAndBound.h"

#include "PBeFS/bnb/ParallelBranchAndBound.h"

#include "PBeFS/bnb/RacingBranchAndBound.h"

#include "PBeFS/bnb/SelfSplitBranchAndBound.h"

#include "PBeFS/bnb/SkeletonBranchAndBound.h"

#include "PBeFS/bnb/StealingBranchAndBound.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*----------------------------- ENUM BBScheme ------------------------------*/
/*--------------------------------------------------------------------------*/
/// the schemes of the B&B of the core
/** Each has a name, given by bb_scheme_name() and read by bb_scheme(). */

//! [branch-and-bound-sig-scheme]
enum class BBScheme {
 sequential ,      ///< one worker [see BranchAndBoundSearch]
 shared ,          ///< one shared queue [see SharedBranchAndBound]
 distributed ,     ///< a queue per worker [see DistributedBranchAndBound]
 deterministic ,   ///< synchronous rounds [see DeterministicBranchAndBound]
 selfsplit ,       ///< a split of a sampling [see SelfSplitBranchAndBound]
 stealing ,        ///< work stealing [see StealingBranchAndBound]
 multiqueue ,      ///< a MultiQueue [see MultiQueueBranchAndBound]
 depth_bounded ,   ///< depth-first, spawning above a depth [see BBRule]
 budget ,          ///< depth-first, spawning after a budget [see BBRule]
 stack_stealing ,  ///< depth-first, stealing from the stacks [see BBRule]
 ordered ,         ///< depth-first, ordered tasks [see BBRule]
 affinity          ///< local queues and a pool [see AffinityBranchAndBound]
 };
//! [branch-and-bound-sig-scheme]

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {
 /// the names of the schemes, in the order of BBScheme
 inline constexpr std::array< std::string_view , 12 > bb_scheme_names = {
  "sequential" , "shared" , "distributed" , "deterministic" , "selfsplit" ,
  "stealing" , "multiqueue" , "depthbounded" , "budget" , "stackstealing" ,
  "ordered" , "affinity" };
 }  // end( namespace detail )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the name of the scheme s

[[nodiscard]] inline std::string_view bb_scheme_name( BBScheme s ) {
 return( detail::bb_scheme_names.at( std::size_t( s ) ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the scheme of the given name; throws std::invalid_argument if there is
/// none

[[nodiscard]] inline BBScheme bb_scheme( std::string_view name ) {
 for( std::size_t i = 0 ; i < detail::bb_scheme_names.size() ; ++i )
  if( detail::bb_scheme_names[ i ] == name )
   return( BBScheme( i ) );
 throw( std::invalid_argument( "bb_scheme: unknown scheme " +
                               std::string( name ) ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// k( b ) on the search b of the problem by the scheme s on the given
/// runtime, with the given options (but for o.race), and its result: the
/// caller sets on b an observer, an executor or a feed before its solve(),
/// as parallel_branch_and_bound() does; throws std::invalid_argument for
/// the scheme multiqueue if the values are not atomic with no lock [see
/// MultiQueueValue]

template< BranchAndBound P , ADS::WorkerExecutor Executor = ADS::ThreadPool ,
          class Observer = NullObserver , class K >
decltype( auto ) with_scheme( const P & problem , BBScheme s ,
                              const BasicParallelBBOptions< bb_value_t< P > > &
                               o , K && k )
{
 const auto run = [ & ]< class S >( std::type_identity< S > ) ->
  decltype( auto ) {
  S b( problem , o );
  return( k( b ) );
  };
 const auto skeleton = [ & ]( BBRule r ) -> decltype( auto ) {
  SkeletonBranchAndBound< P , Executor , Observer > b( problem , r , o );
  return( k( b ) );
  };
 switch( s ) {
  case( BBScheme::sequential ):
   return( run( std::type_identity< BranchAndBoundSearch< P , Observer > >{}
                ) );
  case( BBScheme::shared ):
   return( run( std::type_identity< SharedBranchAndBound< P , Executor ,
                                                          Observer > >{} ) );
  case( BBScheme::distributed ):
   return( run( std::type_identity< DistributedBranchAndBound< P , Executor ,
                                                            Observer > >{} ) );
  case( BBScheme::deterministic ):
   return( run( std::type_identity< DeterministicBranchAndBound< P ,
                                                Executor , Observer > >{} ) );
  case( BBScheme::selfsplit ):
   return( run( std::type_identity< SelfSplitBranchAndBound< P , Executor ,
                                                            Observer > >{} ) );
  case( BBScheme::multiqueue ):
   if constexpr( MultiQueueValue< bb_value_t< P > > )
    return( run( std::type_identity< MultiQueueBranchAndBound< P , Executor ,
                                                            Observer > >{} ) );
   else
    throw( std::invalid_argument( "with_scheme: the scheme multiqueue "
                                  "needs values atomic with no lock" ) );
  case( BBScheme::depth_bounded ):
   return( skeleton( BBRule::depth_bounded ) );
  case( BBScheme::budget ):
   return( skeleton( BBRule::budget ) );
  case( BBScheme::stack_stealing ):
   return( skeleton( BBRule::stack_stealing ) );
  case( BBScheme::ordered ):
   return( skeleton( BBRule::ordered ) );
  case( BBScheme::affinity ):
   return( run( std::type_identity< AffinityBranchAndBound< P , Executor ,
                                                            Observer > >{} ) );
  default:
   return( run( std::type_identity< StealingBranchAndBound< P , Executor ,
                                                            Observer > >{} ) );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the B&B of the problem by the scheme s on the given runtime, with the
/// given options, from the given nodes [see BranchAndBoundSearch::solve()]
/// or from the root if none, after a race of the settings of o.race if
/// there are any [see RacingBranchAndBound.h], taking also the nodes of
/// the feed while it runs if one is given [see BBFeed]; throws
/// std::invalid_argument for the scheme multiqueue if the values are not
/// atomic with no lock [see MultiQueueValue], and for a feed given to a race
/// or to a scheme other than sequential, shared and affinity; the observer,
/// if given, is that of the search of the scheme [see SearchObserver.h];
/// the executor, if given, runs the racers and the workers of the search
/// of the scheme after the race [see set_executor() of the searches], so
/// that a caller that runs many searches starts its threads once; it must
/// have as many threads as the workers of the scheme (none for
/// sequential) and as the settings of the race, or the call throws
/// std::invalid_argument

template< BranchAndBound P , ADS::WorkerExecutor Executor = ADS::ThreadPool ,
          class Observer = NullObserver >
[[nodiscard]] BBSolution< typename P::node_type , bb_value_t< P > >
 parallel_branch_and_bound( const P & problem , BBScheme s ,
                            const BasicParallelBBOptions< bb_value_t< P > > &
                             o = {} ,
                            std::optional< std::vector< BBLeaf<
                             typename P::node_type , bb_value_t< P > > > >
                             seeds = std::nullopt ,
                            BBFeed< typename P::node_type ,
                                    bb_value_t< P > > * feed = nullptr ,
                            Observer * obs = nullptr ,
                            Executor * ex = nullptr )
{
 if( feed && ( ( ! o.race.empty() ) ||
               ( ( s != BBScheme::sequential ) && ( s != BBScheme::shared ) &&
                 ( s != BBScheme::affinity ) ) ) )
  throw( std::invalid_argument( "parallel_branch_and_bound: a feed is "
                                "taken only by the schemes sequential, "
                                "shared and affinity, with no race" ) );
 std::size_t p = ( s == BBScheme::sequential ) ? 0 :
                 std::size_t( o.threads ? o.threads : 1 );
 if( ! o.race.empty() && ( o.mode != BBMode::enumerate ) )
  p = std::max( p , o.race.size() );
 detail::bb_check_executor( ex , p , "parallel_branch_and_bound" );
 if( ! o.race.empty() )
  return( racing_branch_and_bound< P , Executor >( problem , o ,
          [ s , ex ]( const P & q , const auto & ro , auto && starts ) {
           auto x = ro;
           x.race.clear();
           return( parallel_branch_and_bound< P , Executor , NullObserver >(
                    q , s , x , std::move( starts ) , nullptr , nullptr ,
                    ex ) );
           } , std::move( seeds ) , ex ) );
 const auto solve = [ & ]( auto & b ) {
  if constexpr( requires { b.set_feed( feed ); } )
   b.set_feed( feed );
  if constexpr( observes< Observer > &&
                requires { b.set_observer( *obs ); } )
   if( obs )
    b.set_observer( *obs );
  if constexpr( requires { b.set_executor( *ex ); } )
   if( ex )
    b.set_executor( *ex );
  return( seeds ? b.solve( std::move( *seeds ) ) : b.solve() );
  };
 return( with_scheme< P , Executor , Observer >( problem , s , o , solve ) );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_BranchAndBoundScheme */

/*--------------------------------------------------------------------------*/
/*-------------------- End File BranchAndBoundScheme.h ---------------------*/
/*--------------------------------------------------------------------------*/
