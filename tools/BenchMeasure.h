/*--------------------------------------------------------------------------*/
/*-------------------------- File BenchMeasure.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The region of a benchmark that its counts measure: measured( f ) calls
 * f() in a function that is never inlined, so that a profiler can count
 * the instructions in it alone. The benchmarks call it around the search,
 * and leave out of it the reading of the instance, the building of the
 * Domain and of its tables, the changes of an incremental run applied by
 * the benchmark (the Changer of lpaworld) with the events they deliver,
 * and the checks against a search from scratch. tools/bench/counts.py
 * counts the region by callgrind --toggle-collect='*bench::measured*',
 * which counts the thread that calls it, so that it counts a run of more
 * than one worker whole instead.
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

#ifndef __PBeFS_BenchMeasure
 #define __PBeFS_BenchMeasure
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <utility>

#include "ADS/Portable.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace PBeFS_di_unipi_it::bench {

/// calls f() and returns what it returns, never inlined [see the file]

template< class F >
ADS_NOINLINE decltype( auto ) measured( F && f )
{
 return( std::forward< F >( f )() );
 }

}  // end( namespace PBeFS_di_unipi_it::bench )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_BenchMeasure */

/*--------------------------------------------------------------------------*/
/*------------------------ End File BenchMeasure.h -------------------------*/
/*--------------------------------------------------------------------------*/
