/*--------------------------------------------------------------------------*/
/*------------------------ File TraceSearchDomains.h -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The Domains of TraceSearch, one PBEFS_TRACE_DOMAIN( D ) per line, which
 * the includer defines: TraceSearchPart.cpp numbers them from 1 in this
 * order, and the build compiles it for each of them, counting the lines
 * that start with PBEFS_TRACE_DOMAIN [see TraceSearchPart.cpp].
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

// the sliding-tile puzzles, the 8-puzzle with h1 and h2, the 15-puzzle with
// h2 and with the tables of 5-5-5
PBEFS_TRACE_DOMAIN( MisplacedTiles )
PBEFS_TRACE_DOMAIN( EightPuzzle )
PBEFS_TRACE_DOMAIN( FifteenPuzzle )
PBEFS_TRACE_DOMAIN( SlidingTilePDB< 4 , 4 > )

// the grid and the queens
PBEFS_TRACE_DOMAIN( Grid< 8 > )
PBEFS_TRACE_DOMAIN( NQueens )

// the cube, with no heuristic and with the tables of Korf
PBEFS_TRACE_DOMAIN( RubiksCube )
PBEFS_TRACE_DOMAIN( PDBDomain< RubiksCube , RubikPDBHeuristic > )

// the pancakes and TopSpin
PBEFS_TRACE_DOMAIN( PancakePuzzle< 10 > )
PBEFS_TRACE_DOMAIN( PancakePuzzle< 14 > )
PBEFS_TRACE_DOMAIN( TopSpin< 12 , 4 > )

// the Towers of Hanoi, with no heuristic and with their tables
PBEFS_TRACE_DOMAIN( TowersOfHanoi< 8 > )
PBEFS_TRACE_DOMAIN( PDBDomain< TowersOfHanoi< 8 > , HanoiPDB > )
PBEFS_TRACE_DOMAIN( TowersOfHanoi< 10 > )
PBEFS_TRACE_DOMAIN( PDBDomain< TowersOfHanoi< 10 > , HanoiPDB > )

/*--------------------------------------------------------------------------*/
/*--------------------- End File TraceSearchDomains.h ----------------------*/
/*--------------------------------------------------------------------------*/
