/*--------------------------------------------------------------------------*/
/*----------------------------- File Result.h ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for how a search of either family ends: the enum Outcome,
 * of which Status (the name of the searches of a Domain) and BBStatus (that
 * of the branch-and-bound) are aliases, so that a search reports one kind
 * of outcome whichever family it belongs to. Each value has the names of
 * both families where they differ: solved and optimal, unsolvable and
 * infeasible. The values are ordered: first those proved (proved()), then
 * the limits (resumable()); an error is an exception, not an outcome.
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

#ifndef __PBeFS_Result
 #define __PBeFS_Result
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/// how a search ended
/** The values are numbered from 0 in this order, which the tools use to
 * index the names they print. */

enum class Outcome {
 optimal ,                ///< a solution has been found, optimal within the
                          ///< tolerance (B&B) or the bound of the weight
 solved = optimal ,       ///< the name of optimal for the searches of a
                          ///< Domain
 infeasible ,             ///< there is no solution (OPEN emptied without
                          ///< reaching a goal, or no feasible solution
                          ///< exists, nor was given)
 unsolvable = infeasible ,  ///< the name of infeasible for the searches of
                            ///< a Domain
 node_limit ,             ///< the node limit was reached first; an anytime
                          ///< search keeps the best solution found
 time_limit ,             ///< the time limit was reached first
 disk_limit               ///< the limit on the bytes on the disk was
                          ///< reached first
 };

/// true if the outcome is proved: a solution optimal within the tolerance
/// (or the bound of the weight), or the proof that there is none

[[nodiscard]] constexpr bool proved( Outcome o ) noexcept
{
 return( ( o == Outcome::optimal ) || ( o == Outcome::infeasible ) );
 }

/// true if a limit ended the search, which a search that keeps its state
/// resumes when it is called again, and any other search restarts

[[nodiscard]] constexpr bool resumable( Outcome o ) noexcept
{
 return( ! proved( o ) );
 }

/// how a search of a Domain ended [see Outcome]
using Status = Outcome;

/// how a B&B ended [see Outcome]
using BBStatus = Outcome;

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Result */

/*--------------------------------------------------------------------------*/
/*---------------------------- End File Result.h ---------------------------*/
/*--------------------------------------------------------------------------*/
