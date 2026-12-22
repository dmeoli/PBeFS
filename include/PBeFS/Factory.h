/*--------------------------------------------------------------------------*/
/*----------------------------- File Factory.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the choice of a search by its name, read at run time:
 * one type list of the searches of a Domain, each with its name and its
 * options, whose parameters are read by their names [see Params.h], the
 * schemes of BranchAndBoundScheme.h for a BranchAndBound problem, and the
 * factory over them. search_by_name( m ,
 * name , params , k ) builds the search of the given name on the model m,
 * with the options read from params, a file or a list of pairs (name,
 * value) [see ParamSource], and passes it to the continuation k, since
 * its type depends on the name: k sets an observer or an executor on it
 * and calls solve(); run_by_name( m , name , params ) is the form that
 * returns the result, a Solution for a Domain and a BBSolution for a
 * problem. For a Domain, the names are those of a list of entries
 * [see searches], all the searches by default [see domain_searches]: a
 * program that gives a shorter one compiles only its searches.
 * search_names< M >() lists the names (for the help of a tool and for the
 * message of an unknown name), and read_search_map() reads a file that
 * maps the name of a model to a search and to a file of parameters. The
 * names are compared normalized [see normalize_name()].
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

#ifndef __PBeFS_Factory
 #define __PBeFS_Factory
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>

#include <filesystem>

#include <fstream>

#include <map>

#include <sstream>

#include <stdexcept>

#include <string>

#include <string_view>

#include <tuple>

#include <type_traits>

#include <utility>

#include <vector>

#include "PBeFS/astar/AStar.h"

#include "PBeFS/astar/BreadthFirst.h"

#include "PBeFS/astar/FringeSearch.h"

#include "PBeFS/astar/HDAStar.h"

#include "PBeFS/astar/IDAStar.h"

#include "PBeFS/astar/MQAStar.h"

#include "PBeFS/astar/RBFS.h"

#include "PBeFS/astar/SPAStar.h"

#include "PBeFS/astar/SafePBNF.h"

#include "PBeFS/astar/TDS.h"

#include "PBeFS/bnb/BranchAndBoundScheme.h"

#include "PBeFS/core/Params.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------ THE SEARCHES OF A DOMAIN ------------------------*/
/*--------------------------------------------------------------------------*/

/// an entry of a list of searches [see searches]: the name, the options,
/// the domains it takes (fits) and the construction of the search on the
/// executor X with the observer type Obs, if its class takes one; AStarEntry
/// is A*, and the others are the searches of their names

struct AStarEntry {
 static constexpr std::string_view name = "astar";
 using options = SearchOptions;
 template< class D > static constexpr bool fits = Domain< D >;
 template< class D , class X , class Obs , class K >
 static decltype( auto ) with( const D & d , const options & o , K & k ) {
  AStar< D , astar_open_t< D > , ClosedSlots::index , Obs > s( d , o );
  return( k( s ) );
  }
 };

/// the entry of the breadth-first search [see BreadthFirst]

struct BreadthFirstEntry {
 static constexpr std::string_view name = "bfs";
 using options = SearchOptions;
 template< class D > static constexpr bool fits = Domain< D >;
 template< class D , class X , class Obs , class K >
 static decltype( auto ) with( const D & d , const options & o , K & k ) {
  BreadthFirst< D > s( d , o );
  return( k( s ) );
  }
 };

/// the entry of IDA* [see IDAStar]

struct IDAStarEntry {
 static constexpr std::string_view name = "ida";
 using options = IDAOptions;
 template< class D > static constexpr bool fits = Domain< D >;
 template< class D , class X , class Obs , class K >
 static decltype( auto ) with( const D & d , const options & o , K & k ) {
  IDAStar< D , Obs > s( d , o );
  return( k( s ) );
  }
 };

/// the entry of the recursive best-first search [see RBFS]

struct RBFSEntry {
 static constexpr std::string_view name = "rbfs";
 using options = SearchOptions;
 template< class D > static constexpr bool fits = Domain< D >;
 template< class D , class X , class Obs , class K >
 static decltype( auto ) with( const D & d , const options & o , K & k ) {
  RBFS< D > s( d , o );
  return( k( s ) );
  }
 };

/// the entry of the fringe search [see FringeSearch]

struct FringeEntry {
 static constexpr std::string_view name = "fringe";
 using options = SearchOptions;
 template< class D > static constexpr bool fits = Domain< D >;
 template< class D , class X , class Obs , class K >
 static decltype( auto ) with( const D & d , const options & o , K & k ) {
  FringeSearch< D > s( d , o );
  return( k( s ) );
  }
 };

/// the entry of HDA* with the hash of the states [see HDAStar]

struct HDAStarEntry {
 static constexpr std::string_view name = "hda";
 using options = HDAOptions;
 template< class D > static constexpr bool fits = Domain< D >;
 template< class D , class X , class Obs , class K >
 static decltype( auto ) with( const D & d , const options & o , K & k ) {
  const StateHashDistribution< D > z( d );
  HDAStar< D , StateHashDistribution< D > , X , search_open_t< D > ,
           ADS::ChannelsOf< X > , ClosedSlots::index , Obs > s( d , z , o );
  return( k( s ) );
  }
 };

/// the entry of SPA* [see SPAStar]

struct SPAStarEntry {
 static constexpr std::string_view name = "spa";
 using options = ParallelOptions;
 template< class D > static constexpr bool fits = Domain< D >;
 template< class D , class X , class Obs , class K >
 static decltype( auto ) with( const D & d , const options & o , K & k ) {
  SPAStar< D , X , default_open_t< D > , Obs > s( d , o );
  return( k( s ) );
  }
 };

/// the entry of the A* of the multiqueue [see MQAStar]

struct MQAStarEntry {
 static constexpr std::string_view name = "mqa";
 using options = ParallelOptions;
 template< class D > static constexpr bool fits = Domain< D >;
 template< class D , class X , class Obs , class K >
 static decltype( auto ) with( const D & d , const options & o , K & k ) {
  MQAStar< D , X > s( d , o );
  return( k( s ) );
  }
 };

/// the entry of Safe PBNF, for an NBlockDomain [see SafePBNF]

struct SafePBNFEntry {
 static constexpr std::string_view name = "safepbnf";
 using options = PBNFOptions;
 template< class D > static constexpr bool fits = NBlockDomain< D >;
 template< class D , class X , class Obs , class K >
 static decltype( auto ) with( const D & d , const options & o , K & k ) {
  SafePBNF< D , X , nblock_open_t< D > , Obs > s( d , o );
  return( k( s ) );
  }
 };

/// the entry of TDS [see TDS]

struct TDSEntry {
 static constexpr std::string_view name = "tds";
 using options = TDSOptions;
 template< class D > static constexpr bool fits = Domain< D >;
 template< class D , class X , class Obs , class K >
 static decltype( auto ) with( const D & d , const options & o , K & k ) {
  const StateHashDistribution< D > z( d );
  TDS< D , StateHashDistribution< D > , X > s( d , z , o );
  return( k( s ) );
  }
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a list of the entries of the searches that search_by_name() may build,
/// e.g., searches< IDAStarEntry , SPAStarEntry >: only those are compiled
/// for the model, and the others are unknown names

template< class ... E >
using searches = std::tuple< E ... >;

/// all the searches of a Domain, the list of search_by_name() by default

using domain_searches = searches< AStarEntry , BreadthFirstEntry ,
                                  IDAStarEntry , RBFSEntry , FringeEntry ,
                                  HDAStarEntry , SPAStarEntry , MQAStarEntry ,
                                  SafePBNFEntry , TDSEntry >;

namespace detail {

 // f( std::type_identity< E > ) on the entry E of L named n (normalized)
 template< class R , class L , std::size_t i = 0 , class F >
 R by_entry( const std::string & n , std::string_view all , F & f ) {
  if constexpr( i == std::tuple_size_v< L > )
   throw( std::invalid_argument( "search_by_name: unknown search " + n +
                                 ", not among " + std::string( all ) ) );
  else {
   using E = std::tuple_element_t< i , L >;
   if( normalize_name( E::name ) == n )
    return( f( std::type_identity< E >{} ) );
   return( by_entry< R , L , i + 1 >( n , all , f ) );
   }
  }

 // the names of the entries of L, separated by commas
 template< class L >
 std::string entry_names( void ) {
  std::string r;
  std::apply( [ & ]< class ... E >( E ... ) {
   ( ( r += ( r.empty() ? "" : ", " ) + std::string( E::name ) ) , ... );
   } , L{} );
  return( r );
  }

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the names of the searches of the model type M: those of the list L of
/// the searches of a Domain [see searches], or the schemes of a
/// BranchAndBound problem [see BBScheme], when L is ignored

template< class M , class L = domain_searches >
[[nodiscard]] std::vector< std::string_view > search_names( void )
{
 std::vector< std::string_view > r;
 if constexpr( BranchAndBound< M > )
  r.assign( detail::bb_scheme_names.begin() ,
            detail::bb_scheme_names.end() );
 else
  std::apply( [ & ]< class ... E >( E ... ) { ( r.push_back( E::name ) ,
                                                ... ); } ,
              L{} );
 return( r );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// k( s ) on the search s of the given name on the model m, a Domain or a
/// BranchAndBound problem, run on the executor X with the observer type
/// Observer (the searches whose class takes no observer are built without
/// it), with the options of the source params [see ParamSource], and its
/// result; k gives s an observer or an executor, if any, and calls
/// solve(). For a Domain the names are those of the list L [see
/// searches], and only its searches are compiled; for a problem they are
/// the schemes of BBScheme, and L is ignored. The results of k on all the
/// searches must convert to that on AStar for a Domain, and on the
/// sequential BranchAndBoundSearch for a problem. Throws
/// std::invalid_argument on an unknown name (the message lists the names),
/// on a search that does not take m (e.g., SafePBNF on a Domain with no
/// abstraction) and on parameters that read_params() refuses.

template< class M , ADS::WorkerExecutor X = ADS::ThreadPool ,
          class Observer = NullObserver , class L = domain_searches ,
          class K >
decltype( auto ) search_by_name( const M & m , std::string_view name ,
                                 const ParamSource & params , K && k )
{
 const std::string n = normalize_name( name );
 if constexpr( BranchAndBound< M > ) {
  using O = BasicParallelBBOptions< bb_value_t< M > >;
  using R = decltype( k( std::declval< BranchAndBoundSearch< M ,
                                                    Observer > & >() ) );
  for( std::size_t i = 0 ; i < detail::bb_scheme_names.size() ; ++i )
   if( normalize_name( detail::bb_scheme_names[ i ] ) == n ) {
    O o;
    read_params( o , params );
    return( static_cast< R >( with_scheme< M , X , Observer >( m ,
                                                  BBScheme( i ) , o , k ) ) );
    }
  std::string all;
  for( const auto x : detail::bb_scheme_names )
   all += ( all.empty() ? "" : ", " ) + std::string( x );
  throw( std::invalid_argument( "search_by_name: unknown scheme " +
                                std::string( name ) + ", not among " +
                                all ) );
  }
 else {
  using R = decltype( k( std::declval< AStar< M , astar_open_t< M > ,
                                        ClosedSlots::index , Observer > & >()
                         ) );
  const std::string all = detail::entry_names< L >();
  auto f = [ & ]< class E >( std::type_identity< E > ) -> R {
   if constexpr( E::template fits< M > ) {
    typename E::options o;
    read_params( o , params );
    return( static_cast< R >( E::template with< M , X , Observer >( m , o ,
                                                                    k ) ) );
    }
   else
    throw( std::invalid_argument( "search_by_name: the search " +
                                  std::string( E::name ) +
                                  " does not take this domain" ) );
   };
  return( detail::by_entry< R , L >( n , all , f ) );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the result of the search of the given name on the model m, among those
/// of the list L for a Domain [see search_by_name()]: a Solution for a
/// Domain, a BBSolution for a problem

template< class M , ADS::WorkerExecutor X = ADS::ThreadPool ,
          class L = domain_searches >
[[nodiscard]] auto run_by_name( const M & m , std::string_view name ,
                                const ParamSource & params = {} )
{
 return( search_by_name< M , X , NullObserver , L >( m , name , params ,
                                                    []( auto & s ) {
  return( s.solve() );
  } ) );
 }

/*--------------------------------------------------------------------------*/
/// the search of a model in a map of the models [see read_search_map()]:
/// its name and the file of its parameters (empty for the defaults)

struct SearchChoice {
 std::string search;                            ///< the name of the search
 std::filesystem::path params;                  ///< its parameters
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the map of the models of the file f, a line "model search [params]"
/// each (the text after a # a comment), the files of the parameters
/// relative to the directory of f; throws std::invalid_argument if f
/// cannot be read or a line has fewer than two words

inline std::map< std::string , SearchChoice > read_search_map(
                                         const std::filesystem::path & f )
{
 std::ifstream in( f );
 if( ! in )
  throw( std::invalid_argument( "read_search_map: cannot read " +
                                f.string() ) );
 std::map< std::string , SearchChoice > r;
 std::string line;
 while( std::getline( in , line ) ) {
  if( const auto h = line.find( '#' ) ; h != std::string::npos )
   line.resize( h );
  std::istringstream is( line );
  std::string model , search , params;
  if( ! ( is >> model ) )
   continue;
  if( ! ( is >> search ) )
   throw( std::invalid_argument( "read_search_map: the line " + line +
                                 " has no search" ) );
  SearchChoice & c = r[ model ];
  c.search = search;
  c.params.clear();
  if( is >> params )
   c.params = f.parent_path() / params;
  }
 return( r );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Factory */

/*--------------------------------------------------------------------------*/
/*--------------------------- End File Factory.h ---------------------------*/
/*--------------------------------------------------------------------------*/
