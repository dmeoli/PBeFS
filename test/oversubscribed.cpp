/*--------------------------------------------------------------------------*/
/*------------------------- File oversubscribed.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the searches whose
 * workers exchange nodes by the mailbox of ADS when they share one core
 * [see OneCore]: HDA* (with the synchronous sends and with the lending),
 * HD-LPA*, TDS and HDGBFS, whose workers, each running while the others
 * wait, must neither pile up their messages nor expand ever farther above
 * the optimum.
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

#include "test.h"

/*--------------------------------------------------------------------------*/
/*--------------------------------- CASES ----------------------------------*/
/*--------------------------------------------------------------------------*/
// 2 and 3 workers on one core, in slices of 2048 expansions, on the
// 15-puzzle [see fifteen_cases()]: the optimal cost before a node limit of
// 40 times the nodes of A*, and, but in a light run, whose sanitizers or
// missing optimization slow the workers down to the scale of the idle time
// of the core, at most 4 times the expansions of one worker (A* for HDA*)
// plus 8 slices for each worker, where without the flow control of the
// mailbox [see OutboxHold] they are up to a hundred times more

template< class Executor >
void test_oversubscribed( const std::string & data )
{
 const std::string rt = ", " + executor_name< Executor >();
 using T = OneCoreDomain< FifteenPuzzle >;
 for( const auto & ki : fifteen_cases( korf( data ) , 1 ) ) {
  const FifteenPuzzle d( ki.board );
  const auto a = astar( d );
  HDLPAOptions lo;
  const ZobristDistribution< FifteenPuzzle > z1( d );
  const auto l1 = HDLPAStar< FifteenPuzzle , decltype( z1 ) , Executor >(
                   d , z1 , lo ).solve();
  for( unsigned p : { 2u , 3u } ) {
   const std::string tag = ", " + std::to_string( p ) + " workers on one "
                           "core, " + ki.name + rt;
   constexpr unsigned slice = 2048;
   const auto within = [ & ]( const auto & sol , std::uint64_t ref ,
                              const std::string & what ) {
    check_solution( d , sol , ki.cost , what + tag );
    if( ! light_run() )
     check( sol.stats.expanded <= 4 * ref + 8 * p * slice , what +
            " expands at most 4 times as one worker and 8 slices each (" +
            std::to_string( sol.stats.expanded ) + " against " +
            std::to_string( ref ) + ")" + tag );
    };
   OneCore core( slice , 200 );
   const T t( d , core );
   const ZobristDistribution< T > z( t );
   HDAOptions o;
   o.threads = p;
   o.node_limit = 40 * a.stats.stored;
   within( HDAStar< T , decltype( z ) , Executor >( t , z , o ).solve() ,
           a.stats.expanded , "HDA*[Z]" );
   HDAOptions so( o );
   so.sync_send = true;
   within( HDAStar< T , decltype( z ) , Executor >( t , z , so ).solve() ,
           a.stats.expanded , "HDA*[Z] synchronous sends" );
   HDAOptions len( o );
   len.outsource = 2;
   within( HDAStar< T , decltype( z ) , Executor >( t , z , len ).solve() ,
           a.stats.expanded , "HDA*[Z] lending at a gap of 2" );
   lo.threads = p;
   within( HDLPAStar< T , decltype( z ) , Executor >( t , z , lo ).solve() ,
           l1.stats.expanded , "HD-LPA*" );
   TDSOptions to;
   to.threads = p;
   check_solution( d , TDS< T , decltype( z ) , Executor >( t , z , to )
                        .solve() , ki.cost , "TDS[Z]" + tag );
   ParallelGreedyOptions go;
   go.threads = p;
   go.node_limit = o.node_limit;
   check_path( d , HDGBFS< T , decltype( z ) , Executor >( t , z , go )
                    .solve() , "HDGBFS" + tag );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- INSTANTIATIONS -----------------------------*/
/*--------------------------------------------------------------------------*/

template void test_oversubscribed< ADS::ThreadPool >( const std::string & );
#ifdef PBEFS_HAS_OPENMP
 template void test_oversubscribed< ADS::OpenMPExecutor >(
  const std::string & );
#endif
#ifdef PBEFS_HAS_FASTFLOW
 template void test_oversubscribed< ADS::FastFlowExecutor >(
  const std::string & );
#endif

/*--------------------------------------------------------------------------*/
/*---------------------- End File oversubscribed.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
