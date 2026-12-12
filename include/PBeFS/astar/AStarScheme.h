/*--------------------------------------------------------------------------*/
/*--------------------------- File AStarScheme.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the choice of an optimal best-first search of a Domain
 * by its scheme: AStarScheme names the searches of A* that keep an OPEN
 * and a CLOSED list, astar_scheme() reads it from its name (e.g., from a
 * file of parameters), astar_scheme_supports() tells which of the
 * additions of the searches whose expansions are expensive [see AStar.h]
 * each scheme takes, and run_astar_scheme() and AStarSchemeSearch run the
 * search of the scheme, so that a caller chooses the search by a value
 * rather than by a type. The searches that are not optimal best-first
 * searches of a plain Domain are not among them, and they are used by their
 * own classes: the bounded-suboptimal and anytime ones (FocalSearch,
 * PWAStar, AnytimeAStar), the iterative-deepening ones (IDAStar,
 * ParallelIDAStar, TDS, IDPSDD), the bidirectional ones, which need the
 * reverse Domain, the multi-objective, real-time and incremental ones, the
 * searches on the disk and over MPI, and the builders of abstractions.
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

#ifndef __PBeFS_AStarScheme
 #define __PBeFS_AStarScheme
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>

#include <atomic>

#include <cstdint>

#include <memory>

#include <optional>

#include <stdexcept>

#include <string>

#include <string_view>

#include "PBeFS/astar/AStar.h"

#include "PBeFS/astar/BatchAStar.h"

#include "PBeFS/astar/EPASE.h"

#include "PBeFS/astar/FarmAStar.h"

#include "PBeFS/astar/HDAStar.h"

#include "PBeFS/astar/MQAStar.h"

#include "PBeFS/astar/MultiAStar.h"

#include "PBeFS/astar/PASE.h"

#include "PBeFS/astar/PSDD.h"

#include "PBeFS/astar/SafePBNF.h"

#include "PBeFS/astar/SPAStar.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*---------------------------- ENUM AStarScheme ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the optimal best-first searches of a Domain
/** Each has a name, given by astar_scheme_name() and read by
 * astar_scheme(). The schemes safepbnf, psdd and bfpsdd need an
 * NBlockDomain, pase a PairwiseDomain and epase a PairwiseDomain that is
 * an EdgeDomain [see astar_scheme_runs_on()]. */

//! [astar-scheme-sig-scheme]
enum class AStarScheme {
 astar ,        ///< sequential A* [see AStar]
 batch ,        ///< K nodes a cycle, on an Executor [see BatchAStar]
 hda ,          ///< hash distributed A* [see HDAStar]
 farm ,         ///< a master and its workers [see FarmAStar]
 kbfs ,         ///< the farm by synchronous rounds [see FarmOptions]
 spastar ,      ///< one shared OPEN under a lock [see SPAStar]
 mqastar ,      ///< one shared MultiQueue [see MQAStar]
 multiastar ,   ///< a portfolio of A* searches [see MultiAStar]
 safepbnf ,     ///< nblocks with no lock [see SafePBNF]
 psdd ,         ///< breadth-first layers of nblocks [see PSDD]
 bfpsdd ,       ///< best-first layers of nblocks [see BFPSDD]
 pase ,         ///< the states safe to expand [see PASE]
 epase          ///< the edges safe to evaluate [see EPASE]
 };
//! [astar-scheme-sig-scheme]

/*--------------------------------------------------------------------------*/
/*---------------------------- ENUM AStarFeature ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the additions that a scheme may take [see astar_scheme_supports()]

//! [astar-scheme-sig-feature]
enum class AStarFeature {
 ordered ,      ///< the canonical path of an OrderedDomain, exhaustive
 exhaustive ,   ///< SearchOptions::tie_gap_abs, tie_gap_rel, upper_bound
 generation ,   ///< SearchOptions::goal_at_generation, when exhaustive
 budget ,       ///< the budget of a BudgetDomain
 dominance ,    ///< the dominance of a DominatingDomain
 worker ,       ///< the index of the worker of a WorkerDomain
 executor ,     ///< an Executor of the caller
 reusable ,     ///< search() on kept structures [see AStarSchemeSearch]
 prove          ///< SearchOptions::bound_mode BoundMode::prove
 };
//! [astar-scheme-sig-feature]

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

/// the names of the schemes, in the order of AStarScheme
inline constexpr std::array< std::string_view , 13 > astar_scheme_names = {
 "astar" , "batch" , "hda" , "farm" , "kbfs" , "spastar" , "mqastar" ,
 "multiastar" , "safepbnf" , "psdd" , "bfpsdd" , "pase" , "epase" };

/// the names of the features, in the order of AStarFeature
inline constexpr std::array< std::string_view , 9 > astar_feature_names = {
 "ordered" , "exhaustive" , "generation" , "budget" , "dominance" ,
 "worker" , "executor" , "reusable" , "prove" };

namespace detail {

 /// the bit of the feature f
 [[nodiscard]] constexpr std::uint16_t astar_bit( AStarFeature f )
  noexcept {
  return( std::uint16_t( 1u << unsigned( f ) ) );
  }

 /// the features of the schemes, in the order of AStarScheme
 inline constexpr std::array< std::uint16_t , 13 > astar_scheme_features = {
  // astar
  std::uint16_t( astar_bit( AStarFeature::ordered ) |
                 astar_bit( AStarFeature::exhaustive ) |
                 astar_bit( AStarFeature::generation ) |
                 astar_bit( AStarFeature::budget ) |
                 astar_bit( AStarFeature::dominance ) |
                 astar_bit( AStarFeature::worker ) |
                 astar_bit( AStarFeature::reusable ) |
                 astar_bit( AStarFeature::prove ) ) ,
  // batch
  std::uint16_t( astar_bit( AStarFeature::ordered ) |
                 astar_bit( AStarFeature::exhaustive ) |
                 astar_bit( AStarFeature::generation ) |
                 astar_bit( AStarFeature::budget ) |
                 astar_bit( AStarFeature::dominance ) |
                 astar_bit( AStarFeature::worker ) |
                 astar_bit( AStarFeature::executor ) |
                 astar_bit( AStarFeature::reusable ) |
                 astar_bit( AStarFeature::prove ) ) ,
  // hda
  std::uint16_t( astar_bit( AStarFeature::ordered ) |
                 astar_bit( AStarFeature::exhaustive ) |
                 astar_bit( AStarFeature::generation ) |
                 astar_bit( AStarFeature::budget ) |
                 astar_bit( AStarFeature::worker ) |
                 astar_bit( AStarFeature::executor ) |
                 astar_bit( AStarFeature::prove ) ) ,
  // farm
  std::uint16_t( astar_bit( AStarFeature::ordered ) |
                 astar_bit( AStarFeature::exhaustive ) |
                 astar_bit( AStarFeature::generation ) |
                 astar_bit( AStarFeature::budget ) |
                 astar_bit( AStarFeature::worker ) |
                 astar_bit( AStarFeature::executor ) |
                 astar_bit( AStarFeature::prove ) ) ,
  // kbfs
  std::uint16_t( astar_bit( AStarFeature::ordered ) |
                 astar_bit( AStarFeature::exhaustive ) |
                 astar_bit( AStarFeature::generation ) |
                 astar_bit( AStarFeature::budget ) |
                 astar_bit( AStarFeature::worker ) |
                 astar_bit( AStarFeature::executor ) |
                 astar_bit( AStarFeature::prove ) ) ,
  // spastar
  std::uint16_t( astar_bit( AStarFeature::worker ) |
                 astar_bit( AStarFeature::executor ) ) ,
  // mqastar
  std::uint16_t( astar_bit( AStarFeature::worker ) |
                 astar_bit( AStarFeature::executor ) ) ,
  // multiastar
  astar_bit( AStarFeature::executor ) ,
  // safepbnf
  std::uint16_t( astar_bit( AStarFeature::worker ) |
                 astar_bit( AStarFeature::executor ) ) ,
  // psdd
  std::uint16_t( astar_bit( AStarFeature::worker ) |
                 astar_bit( AStarFeature::executor ) ) ,
  // bfpsdd
  std::uint16_t( astar_bit( AStarFeature::worker ) |
                 astar_bit( AStarFeature::executor ) ) ,
  // pase
  std::uint16_t( astar_bit( AStarFeature::worker ) |
                 astar_bit( AStarFeature::executor ) ) ,
  // epase
  astar_bit( AStarFeature::executor ) };

 }  // end( namespace detail )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the name of the scheme s

[[nodiscard]] inline std::string_view astar_scheme_name( AStarScheme s ) {
 return( astar_scheme_names.at( std::size_t( s ) ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the name of the feature f

[[nodiscard]] inline std::string_view astar_feature_name( AStarFeature f ) {
 return( astar_feature_names.at( std::size_t( f ) ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the scheme of the given name; throws std::invalid_argument, with the
/// names of the schemes, if there is none

[[nodiscard]] inline AStarScheme astar_scheme( std::string_view name ) {
 for( std::size_t i = 0 ; i < astar_scheme_names.size() ; ++i )
  if( astar_scheme_names[ i ] == name )
   return( AStarScheme( i ) );
 std::string all;
 for( std::string_view n : astar_scheme_names )
  ( all += all.empty() ? "" : ", " ) += n;
 throw( std::invalid_argument( "astar_scheme: unknown scheme " +
                               std::string( name ) + " (the schemes are " +
                               all + ")" ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if the scheme s takes the feature f: ordered, that on an
/// OrderedDomain its exhaustive search returns the canonical path of
/// Corollary 2.37 of the manual whatever the schedule of its workers;
/// exhaustive, that it takes the options of the exhaustive termination
/// [see TieGapLimit]; generation, that its exhaustive search lowers z
/// when it generates a goal, with SearchOptions::goal_at_generation;
/// budget, dominance and worker, that it passes the budget, drops the
/// dominated states and passes the index of the worker
/// [see BudgetDomain, DominatingDomain and WorkerDomain]; executor, that
/// it runs on an Executor of the caller; reusable, that
/// AStarSchemeSearch::search() runs it on the structures of the last one;
/// prove, that it takes SearchOptions::bound_mode BoundMode::prove

[[nodiscard]] constexpr bool astar_scheme_supports( AStarScheme s ,
                                                    AStarFeature f ) {
 return( ( detail::astar_scheme_features.at( std::size_t( s ) ) &
           detail::astar_bit( f ) ) != 0 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if the scheme s runs on the Domain D: always but for safepbnf,
/// psdd and bfpsdd, which need an NBlockDomain, pase, which needs a
/// PairwiseDomain, and epase, which needs a PairwiseDomain that is an
/// EdgeDomain

template< Domain D >
[[nodiscard]] constexpr bool astar_scheme_runs_on( AStarScheme s ) {
 switch( s ) {
  case( AStarScheme::safepbnf ):
  case( AStarScheme::psdd ):
  case( AStarScheme::bfpsdd ):
   return( NBlockDomain< D > );
  case( AStarScheme::pase ):
   return( PairwiseDomain< D > );
  case( AStarScheme::epase ):
   return( PairwiseDomain< D > && EdgeDomain< D > );
  default:
   return( true );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

namespace detail {

 /// the threads that the scheme s runs with p workers: p, the caller
 /// included, but for the farms, whose master and p - 1 workers (one at
 /// least) are p threads, 2 if p is 1
 [[nodiscard]] inline unsigned astar_scheme_threads( AStarScheme s ,
                                                     unsigned p ) noexcept {
  if( p == 0 )
   p = 1;
  if( ( s == AStarScheme::farm ) || ( s == AStarScheme::kbfs ) )
   return( p < 2 ? 2 : p );
  return( p );
  }

 /// throws std::invalid_argument, naming who, the scheme s and the
 /// feature, if the options o, or the Executor ex, ask s for a feature
 /// that it does not take, or if s does not run on D
 template< Domain D , ADS::WorkerExecutor Executor >
 void check_astar_scheme( AStarScheme s , const ParallelOptions & o ,
                          const Executor * ex , const char * who ) {
  const auto refuse = [ & ]( AStarFeature f ) {
   throw( std::invalid_argument( std::string( who ) + ": the scheme " +
                                 std::string( astar_scheme_name( s ) ) +
                                 " does not support the feature " +
                                 std::string( astar_feature_name( f ) ) ) );
   };
  if( TieGapLimit< double >( o , who ).on() &&
      ! astar_scheme_supports( s , AStarFeature::exhaustive ) )
   refuse( AStarFeature::exhaustive );
  if( ( o.bound_mode == BoundMode::prove ) &&
      ! astar_scheme_supports( s , AStarFeature::prove ) )
   refuse( AStarFeature::prove );
  if( ex && ! astar_scheme_supports( s , AStarFeature::executor ) )
   refuse( AStarFeature::executor );
  if( ! astar_scheme_runs_on< D >( s ) )
   throw( std::invalid_argument( std::string( who ) + ": the scheme " +
                                 std::string( astar_scheme_name( s ) ) +
                                 " does not run on this Domain" ) );
  if constexpr( ! InterleavesTurns< Executor > )
   if( ex && ( s != AStarScheme::batch ) &&
       ( ex->concurrency() < astar_scheme_threads( s , o.threads ) ) )
    throw( std::invalid_argument( std::string( who ) + ": the Executor "
                                  "has fewer threads than the scheme " +
                                  std::string( astar_scheme_name( s ) ) +
                                  " runs" ) );
  }

 /// the options of FarmAStar for p threads, the master included
 [[nodiscard]] inline FarmOptions farm_options( const ParallelOptions & o ,
                                                bool synchronous ) {
  FarmOptions fo( o );
  fo.threads = o.threads > 2 ? o.threads - 1 : 1;
  fo.synchronous = synchronous;
  return( fo );
  }

 /// the Solution of the search t, run on the Executor ex if given, with
 /// the stop flag stop
 template< class Executor , class T >
 [[nodiscard]] auto run_on( T && t , Executor * ex ,
                            const std::atomic< bool > * stop ) {
  if( ex )
   t.set_executor( *ex );
  t.set_stop( stop );
  return( t.solve() );
  }

 }  // end( namespace detail )

namespace detail {

 /// run_astar_scheme() with the stop flag stop [see AStar::set_stop()],
 /// with no check of the options
 template< Domain D , ADS::WorkerExecutor Executor >
 [[nodiscard]] Solution< state_t< D > , cost_t< D > > run_astar_scheme(
  AStarScheme s , const D & domain , const ParallelOptions & o ,
  Executor * ex , const std::atomic< bool > * stop )
 {
  switch( s ) {
   case( AStarScheme::astar ): {
    AStar< D > a( domain , o );
    a.set_stop( stop );
    return( a.solve() );
    }
   case( AStarScheme::batch ): {
    BatchOptions bo;
    static_cast< SearchOptions & >( bo ) = o;
    bo.batch = o.batch;
    BatchAStar< D , batch_open_t< D > , Executor > b( domain , bo );
    std::optional< Executor > own;
    if( ex )
     b.set_executor( ex );
    else
     if( o.threads > 1 )
      b.set_executor( & own.emplace( o.threads ) );
    b.set_stop( stop );
    return( b.solve() );
    }
   case( AStarScheme::hda ): {
    const StateHashDistribution< D > dist( domain );
    return( run_on( HDAStar< D , StateHashDistribution< D > , Executor >(
                     domain , dist , HDAOptions( o ) ) , ex , stop ) );
    }
   case( AStarScheme::farm ):
   case( AStarScheme::kbfs ):
    return( run_on( FarmAStar< D , Executor >(
                     domain , farm_options( o , s == AStarScheme::kbfs ) ) ,
                    ex , stop ) );
   case( AStarScheme::spastar ):
    return( run_on( SPAStar< D , Executor >( domain , o ) , ex , stop ) );
   case( AStarScheme::mqastar ):
    return( run_on( MQAStar< D , Executor >( domain , o ) , ex , stop ) );
   case( AStarScheme::multiastar ):
    return( run_on( MultiAStar< D , Executor >( domain , o ) , ex ,
                    stop ) );
   case( AStarScheme::safepbnf ):
    if constexpr( NBlockDomain< D > ) {
     PBNFOptions po;
     static_cast< ParallelOptions & >( po ) = o;
     return( run_on( SafePBNF< D , Executor >( domain , po ) , ex ,
                     stop ) );
     }
    break;
   case( AStarScheme::psdd ):
    if constexpr( NBlockDomain< D > )
     return( run_on( PSDD< D , Executor >( domain , PSDDOptions( o ) ) ,
                     ex , stop ) );
    break;
   case( AStarScheme::bfpsdd ):
    if constexpr( NBlockDomain< D > )
     return( run_on( BFPSDD< D , Executor >( domain , PSDDOptions( o ) ) ,
                     ex , stop ) );
    break;
   case( AStarScheme::pase ):
    if constexpr( PairwiseDomain< D > ) {
     PASEOptions po;
     static_cast< ParallelOptions & >( po ) = o;
     return( run_on( PASE< D , Executor >( domain , po ) , ex , stop ) );
     }
    break;
   case( AStarScheme::epase ):
    if constexpr( PairwiseDomain< D > && EdgeDomain< D > ) {
     EPASEOptions eo;
     static_cast< ParallelOptions & >( eo ) = o;
     return( run_on( EPASE< D , Executor >( domain , eo ) , ex , stop ) );
     }
    break;
   }
  throw( std::invalid_argument( "run_astar_scheme: unknown scheme" ) );
  }

 }  // end( namespace detail )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the search of the domain by the scheme s, with the options o, on the
/// Executor ex if given
/** The options of the parallel searches give \p o.threads, p, the number
 * of threads, the caller included (0 is 1): the workers of hda, spastar,
 * mqastar, multiastar, safepbnf, psdd, bfpsdd, pase and epase are p, the
 * farm and kbfs have a master and p - 1 workers, one at least, i.e., p
 * threads for p at least 2 and 2 for p = 1, and batch runs the expansions
 * of a batch of \p o.batch nodes on the threads of \p ex, or, if it is
 * not given and p is above 1, on an Executor of p threads that it builds;
 * astar is sequential, and the parallel searches without \p ex build an
 * Executor of the threads they run, for the search. \p ex, if given, must
 * outlive the search and have at least the threads that the scheme runs.
 * Throws std::invalid_argument, naming the scheme and the feature, if the
 * options ask for the exhaustive termination or BoundMode::prove, or
 * \p ex is given, to a scheme that does not take it [see
 * astar_scheme_supports()], and if the scheme does not run on D [see
 * astar_scheme_runs_on()]; the concepts of the
 * Domain that a scheme does not use are not refused, since a Domain may
 * serve several schemes, and astar_scheme_supports() tells which ones it
 * uses. */

template< Domain D , ADS::WorkerExecutor Executor = ADS::ThreadPool >
[[nodiscard]] Solution< state_t< D > , cost_t< D > > run_astar_scheme(
 AStarScheme s , const D & domain , const ParallelOptions & o = {} ,
 Executor * ex = nullptr )
{
 detail::check_astar_scheme< D >( s , o , ex , "run_astar_scheme" );
 return( detail::run_astar_scheme< D , Executor >( s , domain , o , ex ,
                                                   nullptr ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS AStarSchemeSearch -------------------------*/
/*--------------------------------------------------------------------------*/
/// the search of a scheme repeated on the Domains of the caller
/** search() gives the Solution of run_astar_scheme() for the scheme, the
 * Domain and the options given; for the schemes that are reusable [see
 * astar_scheme_supports()] it runs on one search object and on the
 * structures that it keeps from one search to the next [see
 * AStar::search() and BatchAStar::search()], and for the others it runs a
 * new search each time. The constructor checks the options and the
 * Executor as run_astar_scheme() does, and throws std::invalid_argument
 * if they ask the scheme for a feature it does not take. */

template< Domain D , ADS::WorkerExecutor Executor = ADS::ThreadPool >
class AStarSchemeSearch {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using SolutionT = Solution< state_t< D > , cost_t< D > >;  ///< the result

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the scheme, the Domain, the options and the
 /// Executor, if any, which must outlive the object [see
 /// run_astar_scheme()]

 AStarSchemeSearch( AStarScheme s , const D & domain ,
                    const ParallelOptions & o = {} , Executor * ex = nullptr )
  : f_scheme( s ) , f_domain( & domain ) , f_options( o ) , f_ex( ex ) {
  detail::check_astar_scheme< D >( s , o , ex , "AStarSchemeSearch" );
  if( s == AStarScheme::astar )
   f_astar.emplace( domain , o );
  if( s == AStarScheme::batch ) {
   f_batch.emplace( domain , batch_options( o ) );
   own_executor( o.threads );
   }
  }

/*------------------------- OTHER INITIALIZATIONS --------------------------*/
 /// sets the Domain of the next searches, which must outlive them

 void set_domain( const D & domain ) {
  f_domain = & domain;
  if( f_astar )
   f_astar->set_domain( domain );
  if( f_batch )
   f_batch->set_domain( domain );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the options of the next searches (e.g., another upper bound or
 /// tie gap), checked as the constructor checks them, which throws the
 /// same std::invalid_argument and leaves the object as it was; the
 /// structures kept stay [see AStar::set_options()], and batch without
 /// the Executor of the caller builds its own again if the threads change

 void set_options( const ParallelOptions & o ) {
  detail::check_astar_scheme< D >( f_scheme , o , f_ex ,
                                   "AStarSchemeSearch" );
  if( f_astar )
   f_astar->set_options( o );
  if( f_batch ) {
   f_batch->set_options( batch_options( o ) );
   own_executor( o.threads );
   }
  f_options = o;
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the flag, nullptr for none, read with the time limit: once
 /// another thread sets it, the search ends with Status::time_limit [see
 /// SearchOptions::time_limit]; the flag must outlive the searches

 void set_stop( const std::atomic< bool > * stop ) noexcept {
  f_stop = stop;
  if( f_astar )
   f_astar->set_stop( stop );
  if( f_batch )
   f_batch->set_stop( stop );
  }

/*---------------------- METHODS FOR READING THE DATA ----------------------*/
 /// the scheme

 [[nodiscard]] AStarScheme scheme( void ) const noexcept {
  return( f_scheme );
  }

/*-------------------------------- SOLVING ---------------------------------*/
 /// searches the Domain by the scheme, on the kept structures if it is
 /// reusable

 [[nodiscard]] SolutionT search( void ) {
  if( f_astar )
   return( f_astar->search() );
  if( f_batch )
   return( f_batch->search() );
  return( detail::run_astar_scheme< D , Executor >( f_scheme , *f_domain ,
                                                    f_options , f_ex ,
                                                    f_stop ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// empties the kept structures, keeping their memory [see
 /// AStar::reset()]; nothing if the scheme is not reusable

 void reset( void ) {
  if( f_astar )
   f_astar->reset();
  if( f_batch )
   f_batch->reset();
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 /// the options of BatchAStar of o
 [[nodiscard]] static BatchOptions batch_options( const ParallelOptions & o )
 {
  BatchOptions bo;
  static_cast< SearchOptions & >( bo ) = o;
  bo.batch = o.batch;
  return( bo );
  }

 /// the Executor of batch: that of the caller, or else one of p threads
 /// built here if p is above 1, kept while p does not change
 void own_executor( unsigned p ) {
  if( f_ex )
   f_batch->set_executor( f_ex );
  else
   if( p > 1 ) {
    if( ( ! f_own ) || ( f_own_p != p ) ) {
     f_own = std::make_unique< Executor >( p );
     f_own_p = p;
     }
    f_batch->set_executor( f_own.get() );
    }
   else {
    f_batch->set_executor( nullptr );
    f_own.reset();
    }
  }

 AStarScheme f_scheme;                         ///< the scheme
 const D * f_domain;                           ///< the Domain
 ParallelOptions f_options;                    ///< the options
 Executor * f_ex;                              ///< given, or nullptr
 std::unique_ptr< Executor > f_own;            ///< built for batch
 unsigned f_own_p = 0;                         ///< its threads
 std::optional< AStar< D > > f_astar;          ///< astar, if the scheme
 std::optional< BatchAStar< D , batch_open_t< D > , Executor > >
  f_batch;                                     ///< batch, if the scheme
 const std::atomic< bool > * f_stop = nullptr; ///< the stop, if any

 };  // end( class( AStarSchemeSearch ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_AStarScheme */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File AStarScheme.h ------------------------*/
/*--------------------------------------------------------------------------*/
