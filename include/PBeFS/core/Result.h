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
 * the limits (resumable()), then aborted, the failure of an evaluation
 * that the evaluator reports without an exception; an error thrown is an
 * exception, not an outcome.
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
/** The tools print the names of status_name(). */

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
 bound_held ,             ///< the exhaustive search found no path cheaper
                          ///< than SearchOptions::upper_bound [see AStar]
 bound_optimal ,          ///< the search in BoundMode::prove found no path
                          ///< cheaper than SearchOptions::upper_bound,
                          ///< which is therefore the optimal cost; the path
                          ///< is the caller's [see AStar]
 node_limit ,             ///< the node limit was reached first; an anytime
                          ///< search keeps the best solution found
 time_limit ,             ///< the time limit was reached first, or another
                          ///< thread stopped the search; an anytime search
                          ///< keeps the best solution found
 disk_limit ,             ///< the limit on the bytes on the disk was
                          ///< reached first
 aborted                  ///< an evaluation of the B&B failed, the search
                          ///< returning the incumbent found so far [see
                          ///< BasicEvaluation::error]
 };

/// true if the outcome is proved: a solution optimal within the tolerance
/// (or the bound of the weight), the proof that there is none, or the
/// proof that none is cheaper than a given bound

[[nodiscard]] constexpr bool proved( Outcome o ) noexcept
{
 return( ( o == Outcome::optimal ) || ( o == Outcome::infeasible ) ||
         ( o == Outcome::bound_held ) || ( o == Outcome::bound_optimal ) );
 }

/// true if a limit ended the search, which a search that keeps its state
/// resumes when it is called again, and any other search restarts

[[nodiscard]] constexpr bool resumable( Outcome o ) noexcept
{
 return( ( o == Outcome::node_limit ) || ( o == Outcome::time_limit ) ||
         ( o == Outcome::disk_limit ) );
 }

/// the name of the outcome, with the names of the searches of a Domain
/// (solved, unsolvable), which the tools print

[[nodiscard]] constexpr const char * status_name( Outcome o ) noexcept
{
 switch( o ) {
  case( Outcome::optimal ):       return( "solved" );
  case( Outcome::infeasible ):    return( "unsolvable" );
  case( Outcome::bound_held ):    return( "bound_held" );
  case( Outcome::bound_optimal ): return( "bound_optimal" );
  case( Outcome::node_limit ):    return( "node_limit" );
  case( Outcome::time_limit ):    return( "time_limit" );
  case( Outcome::disk_limit ):    return( "disk_limit" );
  case( Outcome::aborted ):       return( "aborted" );
  }
 return( "unknown" );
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
