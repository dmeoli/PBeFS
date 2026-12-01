/*--------------------------------------------------------------------------*/
/*---------------------------- File hda_mpi.cc -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Driver of HDAstarCombMPI of Hash-Distributed-Astar (Jinnai and Fukunaga),
 * the HDA* over MPI of that code, one process per worker, on one instance
 * of the 15-puzzle, to be started under mpirun:
 *
 *     hda-mpi <boards> <line> <dist> <closed>
 *
 * with the boards and dist as in hda.cc, closed the buckets of the closed
 * list of each process. The search ends with MPI_Finalize inside the code,
 * so that each process prints its own lines: the code prints "cost = c"
 * for every solution it finds and "expd: e", "gend: g" at its end, and this
 * driver "sota-rank-seconds: s", the seconds of the search of the process;
 * the parser of the campaign takes the least cost, the sums of e and g and
 * the largest s.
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

#include <cstdio>
#include <cstdlib>
#include <mpi.h>

#include "mpi/hdastar_comb_mpi.hpp"
#include "tiles.hpp"
#include "utils.hpp"

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 MPI_Init( & argc , & argv );
 if( argc < 5 ) {
  std::fprintf( stderr , "usage: hda-mpi <boards> <line> <dist> "
                "<closed>\n" );
  MPI_Abort( MPI_COMM_WORLD , 2 );
  }
 int size , rank;
 MPI_Comm_size( MPI_COMM_WORLD , & size );
 MPI_Comm_rank( MPI_COMM_WORLD , & rank );
 FILE * f = std::fopen( argv[ 1 ] , "r" );
 if( ! f ) {
  std::perror( argv[ 1 ] );
  MPI_Abort( MPI_COMM_WORLD , 2 );
  }
 Tiles t( f , std::atoi( argv[ 2 ] ) );
 std::fclose( f );
 t.set_dist_hash( std::atoi( argv[ 3 ] ) );
 Tiles::State init = t.initial();
 HDAstarCombMPI< Tiles > a( t , size , 0 , 0 ,
                            unsigned( std::strtoul( argv[ 4 ] , nullptr ,
                                                    10 ) ) );
 const double t0 = walltime();
 a.search( init );                         // ends with MPI_Finalize
 std::printf( "sota-rank: %d\nsota-rank-seconds: %.6f\n" , rank ,
              a.wtime - t0 );
 std::fflush( stdout );
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- End File hda_mpi.cc ---------------------------*/
/*--------------------------------------------------------------------------*/
