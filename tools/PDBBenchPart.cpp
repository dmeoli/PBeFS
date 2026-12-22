/*--------------------------------------------------------------------------*/
/*------------------------- File PDBBenchPart.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * solve() of PDBBench, the search of --algo on a Domain, and its
 * instantiation for the Domain of PDBBenchDomains.h numbered
 * PBEFS_PDB_DOMAIN_INDEX (from 1). The build compiles this file once for
 * each Domain, so that each translation unit holds the searches on a
 * single Domain type [see PDBBench.h].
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

#include "PDBBench.h"

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
// the searches of Factory.h that --algo names besides astar, ida, pida and
// hda, which solve() writes out: the parallel searches that the campaigns
// of AStarBench time on the puzzles [see searches]

using pdb_searches = searches< SPAStarEntry , MQAStarEntry , SafePBNFEntry >;

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
// solves d by --algo, --repeat times

template< class D >
void solve( int id , const D & d )
{
 SearchOptions so;
 so.node_limit = std::stoul( opt[ "limit" ] );
 const ParamSource ps( ParamSource::pairs{ { "node_limit" , opt[ "limit" ] } ,
                                           { "threads" , opt[ "threads" ] } } ,
                       true );
 const NodeLayout layout = bench::layout_of( opt[ "layout" ] );
 const std::string & dist = opt[ "dist" ];
 const auto iterations = [ & ]( const auto & s ) {
  for( std::size_t i = 0 ; i < s.stats.by_bound.size() ; ++i ) {
   const bool last = i + 1 == s.stats.by_bound.size();
   std::cout << id << ',' << opt[ "heur" ] << ',' << opt[ "enc" ] << ','
             << opt[ "compress" ] << ',' << opt[ "blank" ] << ','
             << opt[ "reflect" ] << ',' << opt[ "algo" ] << ','
             << opt[ "threads" ] << ',' << s.stats.by_bound[ i ].bound
             << ',' << status_name( last ? s.status : Status::unsolvable )
             << ','
             << ( last && s.solved() ? s.cost : -1 ) << ',';
   print_iteration( std::cout , s.stats.by_bound[ i ] );
   std::cout << '\n';
   }
  std::cout << std::flush;
  };
 const bool iter = opt[ "mode" ] == "iter";
 if( iter && ( opt[ "algo" ] != "ida" ) && ( opt[ "algo" ] != "pida" ) )
  throw( std::invalid_argument( "--mode iter: --algo ida or pida" ) );
 for( int r = std::stoi( opt[ "repeat" ] ) ; r > 0 ; --r ) {
  if( ( opt[ "algo" ] == "ida" ) || ( opt[ "algo" ] == "pida" ) ) {
   IDAOptions io( so );
   io.bpmx = opt[ "bpmx" ] == "1";
   const auto s = opt[ "algo" ] == "ida"
                  ? IDAStar< D >( d , io ).solve()
                  : ParallelIDAStar< D >( d , pida_options() ).solve();
   if( iter )
    iterations( s );
   else
    print( id , s );
   continue;
   }
  if( opt[ "algo" ] == "astar" )
   print( id , astar( d , OpenKind::automatic , so , layout ) );
  else
   if( opt[ "algo" ] == "hda" ) {
    HDAOptions po;
    static_cast< SearchOptions & >( po ) = so;
    po.threads = unsigned( std::stoul( opt[ "threads" ] ) );
    if( bench::sampled_distribution( dist ) ) {
     if( layout != NodeLayout::compact )
      throw( std::invalid_argument( "--layout " + opt[ "layout" ] +
                                    ": hda with --dist Z only" ) );
     if constexpr( FeatureDomain< D > )
      bench::with_sampled_distribution( d , dist , po.threads ,
       std::stoul( opt[ "sample" ] ) , std::stod( opt[ "cost" ] ) ,
       [ & ]( const auto & , const auto & x , const std::string & ) {
        print( id , HDAStar< D , std::remove_cvref_t< decltype( x ) > ,
                             ADS::ThreadPool >( d , x , po ).solve() );
        } );
     else
      throw( std::invalid_argument( "--dist " + dist + ": no features" ) );
     }
    else {
     if( dist != "Z" )
      throw( std::invalid_argument( "unknown distribution " + dist ) );
     const ZobristDistribution< D > z( d );
     if( layout == NodeLayout::wide )
      print( id , bench::hda_wide( d , z , po ) );
     else
      if( layout == NodeLayout::compact_full )
       print( id , bench::hda_full( d , z , po ) );
      else
       print( id , HDAStar< D , ZobristDistribution< D > ,
                            ADS::ThreadPool >( d , z , po ).solve() );
     }
    }
   else  // the others by name [see Factory.h]
    print( id , run_by_name< D , ADS::ThreadPool , pdb_searches >( d ,
                                                   opt[ "algo" ] , ps ) );
  }
 }


/*--------------------------------------------------------------------------*/
/*------------------------------- THE DOMAIN -------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef PBEFS_PDB_DOMAIN_INDEX
 #error "PBEFS_PDB_DOMAIN_INDEX is needed"
#endif

namespace {

/// the Domains of PDBBenchDomains.h, after a void that numbers them from 1

template< class ... T > struct PDBDomains {};

#define PBEFS_PDB_DOMAIN( ... ) , __VA_ARGS__

using AllPDBDomains = PDBDomains< void
#include "PDBBenchDomains.h"
 >;

#undef PBEFS_PDB_DOMAIN

/// the Domain number i of L

template< std::size_t i , class L > struct PDBDomainAt;

template< std::size_t i , class H , class ... T >
struct PDBDomainAt< i , PDBDomains< H , T ... > > :
 PDBDomainAt< i - 1 , PDBDomains< T ... > > {};

template< class H , class ... T >
struct PDBDomainAt< 0 , PDBDomains< H , T ... > > { using type = H; };

}  // end( unnamed namespace )

using BenchD = PDBDomainAt< PBEFS_PDB_DOMAIN_INDEX , AllPDBDomains >::type;

static_assert( ! std::is_void_v< BenchD > );

/*--------------------------------------------------------------------------*/
/*----------------------------- INSTANTIATIONS -----------------------------*/
/*--------------------------------------------------------------------------*/

template void solve< BenchD >( int , const BenchD & );

/*--------------------------------------------------------------------------*/
/*----------------------- End File PDBBenchPart.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
