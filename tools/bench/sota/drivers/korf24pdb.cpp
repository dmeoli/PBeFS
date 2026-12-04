/*--------------------------------------------------------------------------*/
/*--------------------------- File korf24pdb.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Writes the two pattern databases of the 24-puzzle that the solver of
 * Hash-Distributed-Astar reads, pat24.1256712.tab and pat24.34891314.tab,
 * the tables of Korf and Felner (AIJ 2002) of the tiles 1 2 5 6 7 12 and
 * 3 4 8 9 13 14 (the other two being their reflections), built by
 * PatternTable of PBeFS with the blank ignored: one byte per placement,
 * the least number of moves of the tiles of the pattern, each into an
 * adjacent cell that no tile of the pattern holds, the placements (the
 * cells of the tiles, in the order above) in lexicographic order, which is
 * both the order of the file read by that solver and the rank of
 * TilePattern. These tables are consistent, as the A* of that solver needs,
 * since it does not reopen the closed states; those with the blank
 * minimized are larger but not consistent, and with them its A* finds
 * longer paths [see pdbcheck24.cc, which checks the tables].
 *
 *     korf24pdb <directory> [<threads>]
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
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "PBeFS/astar/PatternDatabase.h"

/*--------------------------------------------------------------------------*/

using namespace PBeFS_di_unipi_it;

int main( int argc , char ** argv )
{
 if( argc < 2 ) {
  std::cerr << "usage: korf24pdb <directory> [<threads>]" << std::endl;
  return( 2 );
  }
 const unsigned threads = argc > 2 ? unsigned( std::atoi( argv[ 2 ] ) ) : 0;
 using Table = PatternTable< 5 , 5 , ByteEntries >;
 const std::vector< std::pair< std::string , std::vector< int > > > pats = {
  { "pat24.1256712.tab" , { 1 , 2 , 5 , 6 , 7 , 12 } } ,
  { "pat24.34891314.tab" , { 3 , 4 , 8 , 9 , 13 , 14 } } };
 for( const auto & [ name , tiles ] : pats ) {
  const Table::Pattern p( tiles );
  const auto h = Table::distances( p , BlankRule::ignored , threads );
  const std::string path = std::string( argv[ 1 ] ) + "/" + name;
  std::ofstream out( path , std::ios::binary );
  out.write( reinterpret_cast< const char * >( h.data() ) ,
             std::streamsize( h.size() ) );
  if( ! out ) {
   std::cerr << "korf24pdb: cannot write " << path << std::endl;
   return( 1 );
   }
  std::cout << path << " " << h.size() << " entries" << std::endl;
  }
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File korf24pdb.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
