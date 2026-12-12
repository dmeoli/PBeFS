/*--------------------------------------------------------------------------*/
/*------------------------- File PortfolioSearch.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template PortfolioSearch, a sequence of
 * searches of views of the same graph, each given the cost U of the best
 * path found by those before it: the satisficing ones (GreedySearch and
 * IteratedSearch, by their bound) find a cheaper path or none, and an
 * optimal one (a scheme of AStarScheme in BoundMode::prove [see
 * SearchOptions::bound_mode]) finds a cheaper path, optimal, or proves
 * that none is cheaper than U, without the last layer of f = U that an
 * A* would expand. A typical portfolio is thus a GBFS or a weighted A*,
 * which finds a path quickly, and then A* in BoundMode::prove.
 *
 * A step is a search of a view of the graph, i.e., of a Domain with the
 * same states, costs and goals, possibly with another heuristic or other
 * concepts (e.g., a cheaper heuristic for the greedy steps, or one whose
 * evaluations are deferred for A*); greedy_step(), iterated_step() and
 * scheme_step() build the steps from the options of the searches, which
 * keep their own node limits.
 *
 * \code{.unparsed}
 *  1  procedure PORTFOLIO(steps, U)
 *  2     best ← none
 *  3     for each step S do
 *  4        x ← the outcome of S given U
 *  5        if x is a path cheaper than U then U ← cost(x);  best ← x
 *  6        if x proves that no path is cheaper than U, or S is optimal
 *             and x is a path or no path exists, then stop: best is
 *             optimal
 *  7     return best
 * \endcode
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

#ifndef __PBeFS_PortfolioSearch
 #define __PBeFS_PortfolioSearch
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <functional>

#include <limits>

#include <stdexcept>

#include <string>

#include <utility>

#include <vector>

#include "PBeFS/astar/AStarScheme.h"

#include "PBeFS/astar/IteratedSearch.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS PortfolioStep ---------------------------*/
/*--------------------------------------------------------------------------*/
/// a step of a PortfolioSearch
/** run( U ) searches a view of the graph given the cost U of the best path
 * known (infinite if none), and returns a path cheaper than U, or none;
 * if optimal, a path that it returns is optimal, Status::bound_optimal
 * proves that no path is cheaper than U, and Status::unsolvable that no
 * path exists. */

template< class State , class Cost >
struct PortfolioStep {

 std::string name;                              ///< the name of the step
 std::function< Solution< State , Cost >( double ) > run;  ///< the search
 bool optimal = false;                          ///< the search is optimal

 };  // end( struct( PortfolioStep ) )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the step of a GreedySearch of the view v, which must outlive the
/// search, with the options o, whose bound is lowered to U

template< Domain V >
[[nodiscard]] PortfolioStep< state_t< V > , cost_t< V > > greedy_step(
 const V & v , const GreedyOptions & o , std::string name = "greedy" )
{
 return( PortfolioStep< state_t< V > , cost_t< V > >{
          std::move( name ) , [ & v , o ]( double u ) {
           GreedyOptions x = o;
           x.bound = std::min( x.bound , u );
           return( GreedySearch< V >( v , x ).solve() );
           } , false } );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the step of an IteratedSearch of the view v, which must outlive the
/// search, with the options o, whose bound is lowered to U [see
/// IteratedOptions::bound]; throws std::invalid_argument if o has no phase
/// or does not pass the bound

template< Domain V >
[[nodiscard]] PortfolioStep< state_t< V > , cost_t< V > > iterated_step(
 const V & v , const IteratedOptions & o , std::string name = "iterated" )
{
 if( o.phases.empty() || ! o.pass_bound )
  throw( std::invalid_argument( "iterated_step: no phase, or the bound "
                                "not passed" ) );
 return( PortfolioStep< state_t< V > , cost_t< V > >{
          std::move( name ) , [ & v , o ]( double u ) {
           IteratedOptions x = o;
           x.bound = std::min( x.bound , u );
           return( IteratedSearch< V >( v , x ).solve() );
           } , false } );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the step of the scheme s on the view v, which must outlive the search,
/// with the options o in BoundMode::prove and the upper bound lowered to
/// U, on the Executor ex if given [see run_astar_scheme()]
/** The step is optimal if the weight of o is 1. Throws
 * std::invalid_argument, naming the scheme, if s does not take
 * BoundMode::prove [see AStarFeature::prove] or the other options [see
 * run_astar_scheme()], or if o has a tie gap. */

template< Domain V , ADS::WorkerExecutor Executor = ADS::ThreadPool >
[[nodiscard]] PortfolioStep< state_t< V > , cost_t< V > > scheme_step(
 AStarScheme s , const V & v , const ParallelOptions & o = {} ,
 Executor * ex = nullptr )
{
 ParallelOptions p = o;
 p.bound_mode = BoundMode::prove;
 detail::check_astar_scheme< V >( s , p , ex , "scheme_step" );
 if( ( o.tie_gap_abs != 0 ) || ( o.tie_gap_rel != 0 ) )
  throw( std::invalid_argument( "scheme_step: the prove mode takes no tie "
                                "gap" ) );
 return( PortfolioStep< state_t< V > , cost_t< V > >{
          std::string( astar_scheme_name( s ) ) ,
          [ s , & v , p , ex ]( double u ) {
           ParallelOptions x = p;
           x.upper_bound = std::min( x.upper_bound , u );
           return( run_astar_scheme< V , Executor >( s , v , x , ex ) );
           } , o.weight == 1 } );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS PortfolioSearch --------------------------*/
/*--------------------------------------------------------------------------*/
/// a sequence of searches of views of the same graph, each given the cost
/// of the best path found before it
/** solve() runs the steps in order and keeps the cheapest path. It stops
 * at the first step that proves the path kept optimal: one in
 * Status::bound_optimal, or an optimal step [see PortfolioStep::optimal]
 * that returns a path or Status::unsolvable. It returns the cheapest path
 * with Status::solved, and Solution::bound equal to its cost if it is
 * proven optimal (0 otherwise); with no path, Status::bound_optimal if a
 * step proved that none is cheaper than the upper bound given to the
 * constructor, Status::unsolvable if an optimal step proved that none
 * exists or no step hit its node limit, Status::node_limit otherwise. The
 * counters are summed over the steps, and outcomes() gives the outcome
 * of each step run. */

template< class State , class Cost >
class PortfolioSearch {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using StepT = PortfolioStep< State , Cost >;      ///< the step type
 using SolutionT = Solution< State , Cost >;       ///< the solution type

 /// what a step did
 struct Outcome {
  Status status;                ///< how it ended
  Cost cost;                    ///< the cost of its path, or infinite
  SearchStats stats;            ///< its counters
  };

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// constructor, taking the steps and the cost U of a path known before
 /// the first step (infinite: none); throws std::invalid_argument if
 /// there is no step or a step has no search

 explicit PortfolioSearch( std::vector< StepT > steps ,
                           double upper_bound =
                            std::numeric_limits< double >::infinity() )
  : v_steps( std::move( steps ) ) , f_upper_bound( upper_bound ) {
  if( v_steps.empty() )
   throw( std::invalid_argument( "PortfolioSearch: no step" ) );
  for( const StepT & s : v_steps )
   if( ! s.run )
    throw( std::invalid_argument( "PortfolioSearch: the step " + s.name +
                                  " has no search" ) );
  }

/*-------------------------------- SOLVING ---------------------------------*/
 /// runs the steps, returning the best Solution

 [[nodiscard]] SolutionT solve( void ) {
  Stopwatch clock;
  v_outcomes.clear();
  SolutionT best;
  SearchStats total;
  double u = f_upper_bound;
  bool limit = false , proven = false , none = false;
  Cost proof{};
  for( const StepT & s : v_steps ) {
   SolutionT x = s.run( u );
   add_counters( total , x.stats );
   v_outcomes.push_back( Outcome{ x.status , x.solved() ? x.cost :
                                  infinite_cost< Cost >() , x.stats } );
   limit = limit || ( x.status == Status::node_limit );
   const bool solved = x.solved();
   if( solved && ( double( x.cost ) < u ) ) {
    u = double( x.cost );
    best = std::move( x );
    }
   if( v_outcomes.back().status == Status::bound_optimal ) {
    proof = x.cost;
    proven = true;
    break;
    }
   if( s.optimal && solved ) {
    proven = true;
    break;
    }
   if( s.optimal && ( v_outcomes.back().status == Status::unsolvable ) ) {
    none = proven = true;
    break;
    }
   }
  if( best.solved() )
   best.bound = proven ? best.cost : Cost( 0 );
  else
   if( proven && ! none ) {
    best.status = Status::bound_optimal;
    best.cost = best.bound = proof;
    }
   else
    best.status = ( limit && ! none ) ? Status::node_limit
                                      : Status::unsolvable;
  best.stats = total;
  best.stats.expanded_by = { best.stats.expanded };
  best.stats.stored_by = { best.stats.stored };
  best.stats.seconds = clock.seconds();
  return( best );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the outcomes of the steps run by the last solve(), in order

 [[nodiscard]] const std::vector< Outcome > & outcomes( void ) const
  noexcept {
  return( v_outcomes );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 std::vector< StepT > v_steps;                       ///< the steps
 double f_upper_bound;                               ///< the initial U
 std::vector< Outcome > v_outcomes;                  ///< the steps run

 };  // end( class( PortfolioSearch ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_PortfolioSearch */

/*--------------------------------------------------------------------------*/
/*----------------------- End File PortfolioSearch.h -----------------------*/
/*--------------------------------------------------------------------------*/
