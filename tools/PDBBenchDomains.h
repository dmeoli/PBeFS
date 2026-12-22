/*--------------------------------------------------------------------------*/
/*------------------------- File PDBBenchDomains.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The Domains on which PDBBench solves the instances of the mode search,
 * one PBEFS_PDB_DOMAIN( D ) per line, which the includer defines:
 * PDBBenchPart.cpp numbers them from 1 in this order, and the build
 * compiles it for each of them, counting the lines that start with
 * PBEFS_PDB_DOMAIN [see PDBBenchPart.cpp].
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Università di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*-------------------------------- DOMAINS ---------------------------------*/
/*--------------------------------------------------------------------------*/

// the 15-puzzle and the 24-puzzle with the Manhattan distance
PBEFS_PDB_DOMAIN( SlidingTile< 4 , 4 > )
PBEFS_PDB_DOMAIN( SlidingTile< 5 , 5 > )

// the 15-puzzle with the tables of --heur, in each encoding of --enc
PBEFS_PDB_DOMAIN( SlidingTilePDB< 4 , 4 , ByteEntries > )
PBEFS_PDB_DOMAIN( SlidingTilePDB< 4 , 4 , NibbleEntries > )
PBEFS_PDB_DOMAIN( SlidingTilePDB< 4 , 4 , Mod3Entries > )
PBEFS_PDB_DOMAIN( SlidingTilePDB< 4 , 4 , ParityBitEntries > )
PBEFS_PDB_DOMAIN( SlidingTilePDB< 4 , 4 , MinNibbleEntries > )
PBEFS_PDB_DOMAIN( SlidingTilePDB< 4 , 4 , SparseEntries > )

// the 24-puzzle with the tables of --heur, in each encoding of --enc
PBEFS_PDB_DOMAIN( SlidingTilePDB< 5 , 5 , ByteEntries > )
PBEFS_PDB_DOMAIN( SlidingTilePDB< 5 , 5 , NibbleEntries > )
PBEFS_PDB_DOMAIN( SlidingTilePDB< 5 , 5 , Mod3Entries > )
PBEFS_PDB_DOMAIN( SlidingTilePDB< 5 , 5 , ParityBitEntries > )
PBEFS_PDB_DOMAIN( SlidingTilePDB< 5 , 5 , MinNibbleEntries > )
PBEFS_PDB_DOMAIN( SlidingTilePDB< 5 , 5 , SparseEntries > )

// the 15-puzzle with the cost partitionings of --cp
PBEFS_PDB_DOMAIN( CostPartitionDomain< SlidingTile< 4 , 4 > > )

/*--------------------------------------------------------------------------*/
/*---------------------- End File PDBBenchDomains.h ------------------------*/
/*--------------------------------------------------------------------------*/
