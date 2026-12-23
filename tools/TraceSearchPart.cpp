/*--------------------------------------------------------------------------*/
/*------------------------ File TraceSearchPart.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * run() of TraceSearch, the search of --algo on a Domain, and its
 * instantiation for the Domain of TraceSearchDomains.h numbered
 * PBEFS_TRACE_DOMAIN_INDEX (from 1). The build compiles this file once for
 * each Domain, so that each translation unit holds the searches of the
 * Factory on a single Domain type [see TraceSearch.h].
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Università di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include "TraceSearch.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
// runs --algo on the Domain d with --threads workers and writes its trace

template< class D >
void run( const D & d )
{
 using R = TraceRecorder< HashId< D > >;
 using Open = default_open_t< D >;
 const HashId< D > ids{ & d };
 R rec = recorder( ids );
 const std::string & a = opt[ "algo" ].empty() ? "astar" : opt[ "algo" ];
 ParallelOptions o;
 o.threads = unsigned( number( "threads" ) );
 o.node_limit = std::size_t( number( "limit" ) );
 const auto solve = [ & ]( auto && s ) {
  if constexpr( requires { s.set_observer( rec ); } )
   s.set_observer( rec );
  return( s.solve() );
  };
 Solution< state_t< D > , cost_t< D > > sol;
 if( a == "farm" )
  sol = solve( FarmAStar< D , ADS::ThreadPool , Open , R >( d , o ) );
 else
  if( a == "pase" ) {
   if constexpr( PairwiseDomain< D > ) {
    PASEOptions po;
    static_cast< ParallelOptions & >( po ) = o;
    sol = solve( PASE< D , ADS::ThreadPool , R >( d , po ) );
    }
   else
    throw( std::invalid_argument( "PA*SE takes the puzzles" ) );
   }
  else {  // the searches by name [see Factory.h], idastar and pbnf aliases
   const ParamSource ps( ParamSource::pairs{
                          { "threads" , std::to_string( o.threads ) } ,
                          { "node_limit" , std::to_string( o.node_limit ) } } ,
                         true );
   sol = search_by_name< D , ADS::ThreadPool , R >( d , a == "idastar" ?
                          "ida" : a == "pbnf" ? "safepbnf" : a , ps , solve );
   }
 std::ostringstream os;
 os << a << ": " << ( sol.solved() ? "solved" : "not solved" ) << ", cost "
    << sol.cost << ", expanded " << sol.stats.expanded << ", generated "
    << sol.stats.generated;
 const HashId< D > id{ & d };
 const SearchStats & st = sol.stats;
 std::ostringstream res;
 res << "{\"result\":\"" << ( sol.solved() ? "solved"
     : sol.status == Status::unsolvable ? "unsolvable" : "limit" )
     << "\",\"cost\":" << sol.cost << ",\"path\":[";
 for( std::size_t i = 0 ; i < sol.path.size() ; ++i )
  res << ( i ? ",\"" : "\"" ) << std::hex << id( sol.path[ i ] ) << std::dec
      << "\"";
 res << "],\"stats\":{\"expanded\":" << st.expanded << ",\"reexpanded\":"
     << st.reexpanded << ",\"generated\":" << st.generated
     << ",\"duplicates\":" << st.duplicates << ",\"sent\":" << st.sent
     << ",\"messages\":" << st.messages << ",\"stored\":" << st.stored
     << ",\"iterations\":" << st.iterations << ",\"seconds\":"
     << st.seconds << ",\"expanded_by\":[";
 for( std::size_t i = 0 ; i < st.expanded_by.size() ; ++i )
  res << ( i ? "," : "" ) << st.expanded_by[ i ];
 res << "]}";
 if constexpr( std::is_same_v< state_t< D > , RubiksCube::state_type > )
  cube_path( res , sol.path );
 else
  if constexpr( ! std::is_integral_v< state_t< D > > &&
                requires( const state_t< D > & x ) {
                 x.size(); int( x[ 0 ] ); } )
   array_path( res , sol.path );
 res << ",\"instance\":" << instance_json << "}";
 write( rec , os.str() , res.str() );
 // the states named by their hashes, one per line: the id in hex and the
 // numbers of the state
 if constexpr( requires( const state_t< D > & x ) { x.size(); int( x[ 0 ] ); } )
  if( ! ids.states->by_id.empty() && opt[ "out" ] != "-" ) {
   std::ofstream st( opt[ "out" ] + ".states" );
   for( const auto & [ h , x ] : ids.states->by_id ) {
    st << std::hex << h << std::dec;
    for( std::size_t j = 0 ; j < x.size() ; ++j )
     st << ( j ? "," : " " ) << int( x[ j ] );
    st << "\n";
    }
   }
 }


/*--------------------------------------------------------------------------*/
/*------------------------------- THE DOMAIN -------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef PBEFS_TRACE_DOMAIN_INDEX
 #error "PBEFS_TRACE_DOMAIN_INDEX is needed"
#endif

namespace {

/// the Domains of TraceSearchDomains.h, after a void that numbers them
/// from 1

template< class ... T > struct TraceDomains {};

#define PBEFS_TRACE_DOMAIN( ... ) , __VA_ARGS__

using AllTraceDomains = TraceDomains< void
#include "TraceSearchDomains.h"
 >;

#undef PBEFS_TRACE_DOMAIN

/// the Domain number i of L

template< std::size_t i , class L > struct TraceDomain;

template< std::size_t i , class H , class ... T >
struct TraceDomain< i , TraceDomains< H , T ... > > :
 TraceDomain< i - 1 , TraceDomains< T ... > > {};

template< class H , class ... T >
struct TraceDomain< 0 , TraceDomains< H , T ... > > { using type = H; };

}  // end( unnamed namespace )

using TraceD = TraceDomain< PBEFS_TRACE_DOMAIN_INDEX ,
                           AllTraceDomains >::type;

static_assert( ! std::is_void_v< TraceD > );

/*--------------------------------------------------------------------------*/
/*----------------------------- INSTANTIATIONS -----------------------------*/
/*--------------------------------------------------------------------------*/

template void run< TraceD >( const TraceD & );

/*--------------------------------------------------------------------------*/
/*---------------------- End File TraceSearchPart.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
