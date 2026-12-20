/*--------------------------------------------------------------------------*/
/*------------------------------ File PBeFS.h ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file that includes all of PBeFS, the library of Parallel
 * Best-First Search, save the parts that need an external library: its
 * core [see core.h], the graph searches of A* [see astar.h], the tree
 * searches of Branch-and-Bound [see bnb.h] and the choice of a search by
 * its name [see Factory.h].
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

#ifndef __PBeFS_PBeFS
 #define __PBeFS_PBeFS
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include "PBeFS/core.h"

#include "PBeFS/astar.h"

#include "PBeFS/bnb.h"

#include "PBeFS/Factory.h"

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_PBeFS */

/*--------------------------------------------------------------------------*/
/*---------------------------- End File PBeFS.h ----------------------------*/
/*--------------------------------------------------------------------------*/
