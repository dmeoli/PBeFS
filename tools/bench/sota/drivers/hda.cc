/*--------------------------------------------------------------------------*/
/*------------------------------ File hda.cc -------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Driver of the searches of Hash-Distributed-Astar (Jinnai and Fukunaga,
 * AAAI 2016 and JAIR 2017), whose repository has no main program: it runs
 * the sequential Astar or the threaded HDAstarComb of that code (HDAstar
 * there calls ops(), which only the planning domain has) on one instance
 * of the 15-puzzle, of the 24-puzzle or of multiple sequence alignment, and
 * prints the cost, the expansions, the generations and the seconds of the
 * search alone (neither the reading of the instance nor that of the pattern
 * databases), up to the time that the code records at its end, before the
 * sleep of 5 s with which each thread of HDAstarComb ends.
 *
 *     hda <domain> <file> <line> <algo> <threads> <dist> <closed> [<dir>]
 *
 *     domain   tiles | tiles24 | msa
 *     file     the boards, one per line, cell by cell (tiles, tiles24), or
 *              the sequences in FASTA (msa)
 *     line     the board of the file (1 the first one; ignored by msa)
 *     algo     astar | hdastar
 *     threads  the threads of hdastar
 *     dist     the work distribution of hdastar, i.e., the abstraction of
 *              Zobrist hashing of that code: 0 Zobrist, 4 the two halves
 *              of the 15-puzzle, 4024 the four blocks of the 24-puzzle,
 *              123 and 12345 the tiles 1-3 and 1-5 (HDA*[Z, Astate]); for
 *              msa 1 Zobrist and 5 five positions per feature
 *     closed   the buckets of the closed list (of each thread of hdastar)
 *     dir      the directory of pat24.1256712.tab and pat24.34891314.tab
 *              (tiles24), or the file PAM250 (msa)
 *
 * OPEN, buckets of f that drop the nodes beyond the last one, has 100
 * buckets on the 15-puzzle, 1000 on the 24-puzzle and on msa as many as a
 * bound on the optimal cost [see main()].
 *
 * Built only by fetch.sh against a copy of that code; the file
 * dist_hash.hpp, missing from the repository, is in shim/.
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

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <unistd.h>

#include "astar.hpp"
#include "hdastar_comb.hpp"
#include "msa/msa.hpp"
#include "tiles.hpp"
#include "tiles24.hpp"
#include "utils.hpp"

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
// the cost of a path of unit moves (the goal first)

template< class D >
static unsigned long path_cost( D & , std::vector< typename D::State > & p )
{
 return( p.empty() ? 0 : p.size() - 1 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the cost of an alignment, by the edge costs of the domain

static unsigned long path_cost( MSA & m , std::vector< MSA::State > & p )
{
 unsigned long c = 0;
 for( int i = int( p.size() ) - 1 ; i > 0 ; --i ) {
  int op = 0;
  for( unsigned k = 0 ; k < m.num_of_sequences ; ++k )
   if( p[ i - 1 ].sequence[ k ] != p[ i ].sequence[ k ] )
    op |= 1 << k;
  MSA::State s = p[ i ];
  Edge< MSA > e = m.apply( s , op );
  c += e.cost;
  }
 return( c );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs the search algo on d and prints its counts

template< class D >
static int run( D & d , const std::string & algo , int threads , int dist ,
                unsigned closed , unsigned open )
{
 typename D::State init = d.initial();
 SearchAlg< D > * s;
 if( algo == "astar" )
  s = new Astar< D >( d , open , 1.0 , 1000000 , closed );
 else if( algo == "hdastar" ) {
  d.set_dist_hash( dist );
  s = new HDAstarComb< D >( d , threads , 1000000 , 10000000 , 0 , 0 ,
                            closed , open );
  }
 else {
  std::fprintf( stderr , "hda: unknown algo %s\n" , algo.c_str() );
  return( 1 );
  }
 const double t0 = walltime();
 std::vector< typename D::State > path = s->search( init );
 // the end of the search as the code records it (wtime), since each
 // thread of HDAstarComb sleeps 5 s after it before the threads join
 const double t1 = s->wtime;
 if( path.empty() )
  std::printf( "sota-status: unsolvable\n" );
 else
  std::printf( "sota-status: solved\nsota-cost: %lu\n" ,
               path_cost( d , path ) );
 std::printf( "sota-expanded: %lu\nsota-generated: %lu\n"
              "sota-seconds: %.6f\n" , s->expd , s->gend , t1 - t0 );
 std::fflush( stdout );
 return( 0 );
 }

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 if( argc < 8 ) {
  std::fprintf( stderr , "usage: hda <domain> <file> <line> <algo> "
                "<threads> <dist> <closed> [<dir>]\n" );
  return( 2 );
  }
 const std::string dom = argv[ 1 ] , algo = argv[ 4 ];
 const int line = std::atoi( argv[ 3 ] ) , threads = std::atoi( argv[ 5 ] );
 const int dist = std::atoi( argv[ 6 ] );
 const unsigned closed = unsigned( std::strtoul( argv[ 7 ] , nullptr , 10 ) );
 if( dom == "tiles" || dom == "tiles24" ) {
  FILE * f = std::fopen( argv[ 2 ] , "r" );
  if( ! f ) {
   std::perror( argv[ 2 ] );
   return( 2 );
   }
  if( dom == "tiles" ) {
   Tiles t( f , line );
   std::fclose( f );
   return( run( t , algo , threads , dist , closed , 100 ) );
   }
  // the tables are read from the working directory
  if( ( argc < 9 ) || ( chdir( argv[ 8 ] ) != 0 ) ) {
   std::fprintf( stderr , "hda: tiles24 needs the directory of the "
                 "tables\n" );
   return( 2 );
   }
  static Tiles24 t( f , line );
  std::fclose( f );
  return( run( t , algo , threads , dist , closed , 1000 ) );
  }
 if( dom == "msa" ) {
  if( argc < 9 ) {
   std::fprintf( stderr , "hda: msa needs PAM250\n" );
   return( 2 );
   }
  std::ifstream pam( argv[ 8 ] ) , seq( argv[ 2 ] );
  MSA m( pam , seq );
  // the buckets of OPEN, which drops the nodes of f beyond them: a bound on
  // the optimal cost, that of aligning the sequences column by column, each
  // pair of a column costing at most 25 (17 minus the least score of the
  // matrix, the gap of -8, as the code shifts PAM250)
  unsigned long len = 0;
  for( const auto & q : m.sequences )
   len = std::max( len , ( unsigned long ) q.size() );
  const unsigned long k = m.num_of_sequences;
  return( run( m , algo , threads , dist , closed ,
               unsigned( k * ( k - 1 ) / 2 * 25 * len + 2 ) ) );
  }
 std::fprintf( stderr , "hda: unknown domain %s\n" , dom.c_str() );
 return( 2 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- End File hda.cc -----------------------------*/
/*--------------------------------------------------------------------------*/
