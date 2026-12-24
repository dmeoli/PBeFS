/*--------------------------------------------------------------------------*/
/*----------------------------- File IDAStar.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template IDAStar, the iterative-deepening A*
 * of Korf (1985), which finds an optimal path with a memory linear in its
 * length: a depth-first search bounded by \f$ f = g + h \f$, repeated with
 * the bound raised each time to the least \f$ f \f$ that exceeded it.
 *
 * With the notation of the page "Best-first search and A*" of the
 * documentation, and \f$ h \f$ admissible:
 *
 * \code{.unparsed}
 *  1  procedure IDA*(s₀)
 *  2     β ← h(s₀)
 *  3     loop
 *  4        β' ← ∞
 *  5        if DFS(s₀, 0, β) then return the path
 *  6        if β' = ∞ then return unsolvable
 *  7        β ← β'
 *
 *  1  function DFS(u, g, β)                    ▷ g + h(u) ≤ β
 *  2     if u is a goal then return true
 *  3     for each successor v of u but the parent of u do
 *  4        g' ← g + c(u, v)
 *  5        if g' + h(v) > β then β' ← min(β', g' + h(v)); continue
 *  6        push v on the path
 *  7        if DFS(v, g', β) then return true
 *  8        pop v from the path
 *  9     return false
 * \endcode
 *
 * The parent is skipped by its operator in an OperatorDomain, with the
 * redundant pairs of moves of a TreeOperatorDomain [see Domain.h], and
 * otherwise by comparing the successor with the state two places back on
 * the path; no other duplicate is detected, so that the search fits the
 * domains whose graph has few short cycles, such as the sliding-tile
 * puzzles, where IDA* with a pattern database is the method of Korf and
 * Felner (2002) for the 24-puzzle. The costs must be positive on every
 * cycle, or an iteration may not end, and bounded below by some
 * \f$ \varepsilon > 0 \f$ for the search to end on an infinite graph; and
 * when no goal is reachable the search proves it only on a graph whose
 * cycles the parent pruning removes (an acyclic graph, or one whose only
 * cycles are moves back to the parent), since on one with longer cycles
 * the bound grows without end, unless the node limit stops it.
 * With a bound given, the search is the cost-bounded depth-first search,
 * i.e., the first call of line 5 with that \f$ \beta \f$ and no other: its
 * path, if any, has no node of \f$ f > \beta \f$, but need not be optimal.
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

#ifndef __PBeFS_IDAStar
 #define __PBeFS_IDAStar
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <cstddef>

#include <cstdint>

#include <limits>

#include <optional>

#include <stdexcept>

#include <utility>

#include <vector>

#include "ADS/Portable.h"

#include "PBeFS/astar/Deepening.h"

#include "PBeFS/astar/Domain.h"

#include "PBeFS/astar/Node.h"

#include "PBeFS/core/SearchObserver.h"

#include "PBeFS/core/SearchUtils.h"

#include "PBeFS/astar/Solution.h"

#include "PBeFS/astar/Weight.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS IDAOptions ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the options of IDAStar: those of the searches, and the bounds of
/// IDA*-CR [see Deepening.h]

struct IDAOptions : public SearchOptions , public DeepeningOptions {

 IDAOptions( void ) = default;

 /// the options of the searches, with the classical bounds
 IDAOptions( const SearchOptions & o ) : SearchOptions( o ) {}

 /// bidirectional pathmax (BPMX) of Felner et al. (IJCAI 2005): an expanded
 /// node u takes \f$ h( u ) \leftarrow \max( h( u ) , \max_v h( v ) -
 /// c( u , v ) ) \f$ over its successors v, and is cut if then
 /// \f$ g + h( u ) > \beta \f$; each successor takes
 /// \f$ h( v ) \leftarrow \max( h( v ) , h( u ) - c( u , v ) ) \f$. Both
 /// are lower bounds on \f$ h^* \f$ only if every edge has its opposite of
 /// the same cost (an undirected graph), and the search refuses bpmx on a
 /// Domain that does not say so [see is_undirected() in Domain.h]. A no-op
 /// with a consistent heuristic; false keeps the heuristic as it is
 bool bpmx = false;

 };  // end( struct( IDAOptions ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the parameters of IDAOptions [see Params.h]

template<>
struct params< IDAOptions > {
 static constexpr auto table = std::tuple<>();
 using bases = std::tuple< SearchOptions , DeepeningOptions >;
 };

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS IDAStar ------------------------------*/
/*--------------------------------------------------------------------------*/
/// the iterative-deepening A* search of a Domain
/** The counters of the Solution are summed over the iterations: expanded
 * counts every expansion, those of the states already expanded in an earlier
 * iteration included, and stored is the length of the longest path held, i.e.,
 * the memory of the search in states; SearchStats::by_bound has the bound, the
 * expansions and the generations of each iteration. The node_limit of the
 * SearchOptions bounds the expansions, and the search stops with
 * Status::node_limit when it reaches it (Status::time_limit at the time
 * limit); expected_nodes is not used. With a weight \f$ w > 1 \f$ the
 * thresholds are on \f$ f' = g + w h \f$ [see Weight], and the path found
 * costs at most \f$ w C^* \f$, since every node of an optimal path has
 * \f$ f' \leq w C^* \f$; drop_duplicates does nothing, there being no
 * duplicate detection, and the constructor throws
 * std::invalid_argument if the options ask for an anytime search with a weight
 * other than 1 (with the weight 1, anytime is ignored). With
 * IDAOptions::growth above 1 the bounds are those of IDA*-CR, and the
 * iteration that finds the first goal with a bound above the least f pruned
 * before is completed as a branch-and-bound if IDAOptions::optimal [see
 * Deepening.h]; if it is not, the path need not be within the bound
 * \f$ w C^* \f$, and Solution::bound is the one that the least \f$ f' \f$
 * pruned before gives [see Weight::key_lower_bound]. Observer is called at the
 * events of the search [see SearchObserver.h], the state that the search goes
 * back to included among the generated ones. */

template< Domain D , class Observer = NullObserver >
class IDAStar {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using State = state_t< D >;                       ///< the state type
 using Cost = cost_t< D >;                         ///< the cost type
 using SolutionT = Solution< State , Cost >;       ///< the solution type

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the Domain (which must outlive the IDAStar);
 /// throws std::invalid_argument for an anytime search with a weight, or
 /// for bpmx on a Domain that is not undirected [see IDAOptions::bpmx]

 explicit IDAStar( const D & domain , const IDAOptions & options = {} )
  : f_domain( domain ) , f_options( options ) ,
    f_w( options.weight ) {
  if( options.anytime && ! f_w.unit() )
   throw( std::invalid_argument( "IDAStar: no anytime search" ) );
  if( options.bpmx && ! is_undirected( domain ) )
   throw( std::invalid_argument( "IDAStar: bpmx needs an undirected "
                                 "Domain" ) );
  }

/*------------------------- OTHER INITIALIZATIONS --------------------------*/
 /// sets the observer of the searches, which must outlive them

 void set_observer( Observer & o ) noexcept { f_obs.set( o ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the flag, nullptr for none, read with the time limit: once
 /// another thread sets it, the search ends with Status::time_limit [see
 /// SearchOptions::time_limit]; the flag must outlive the searches

 void set_stop( const std::atomic< bool > * stop ) noexcept {
  f_stop = stop;
  }

/*-------------------------------- SOLVING ---------------------------------*/
 /// searches the Domain, returning the Solution

 [[nodiscard]] SolutionT solve( void ) const {
  return( search( f_w.key( Cost( 0 ) ,
                           Cost( f_domain.heuristic(
                            f_domain.initial_state() ) ) ) , true ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the cost-bounded depth-first search: the first path found whose
 /// nodes have f (f' with a weight) not above bound, which need not be one
 /// of least cost, i.e., one iteration of IDA*; Status::unsolvable if there
 /// is none

 [[nodiscard]] SolutionT solve( Cost bound ) const {
  return( search( f_w.scale( bound ) , false ) );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 /// the iterations of IDA* from bound, or only the first one
 SolutionT search( Cost bound , bool iterate ) const
 {
  Stopwatch clock;
  Observer & obs = f_obs.get( "IDAStar" );
  obs.on_start( 1 );
  Run r( f_domain , detail::SearchBudget( f_options , f_stop , clock ) ,
         f_w , obs , f_options.bpmx );
  const State s0 = f_domain.initial_state();
  const Cost h0 = f_domain.heuristic( s0 );
  r.path.push_back( s0 );
  r.st.stored = 1;                       // the path holds the root
  SolutionT sol;
  const auto iteration = [ & ]( Cost b , bool bnb , Cost low )
   -> std::optional< std::uint64_t > {
   r.bnb = bnb;
   r.best = infinite_cost< Cost >();
   const std::uint64_t before = r.st.expanded , made = r.st.generated;
   obs.on_threshold( 0 , b );
   const bool found = ( f_w.key( Cost( 0 ) , h0 ) <= b ) &&
                      r.dfs( s0 , Cost( 0 ) , h0 , no_op , b );
   r.st.by_bound.push_back( BoundStats{ double( b ) ,
                                        r.st.expanded - before ,
                                        r.st.generated - made , {} , {} } );
   if( found ) {
    sol.status = Status::solved;
    sol.cost = r.cost;
    sol.bound = b > low ? std::min( r.cost , f_w.key_lower_bound( low ) )
                        : f_w.lower_bound( r.cost );
    sol.path = r.path;
    return( std::nullopt );
    }
   if( r.stop ) {               // an incumbent of the branch-and-bound is
    sol.status = r.budget.status();         // kept, with the bound proved
    if( r.best < infinite_cost< Cost >() ) {
     sol.cost = r.best;
     sol.bound = std::min( r.best , f_w.key_lower_bound( low ) );
     sol.path = std::move( r.best_path );
     }
    return( std::nullopt );
    }
   if( r.best < infinite_cost< Cost >() ) {    // the branch-and-bound
    sol.status = Status::solved;
    sol.cost = r.best;
    sol.bound = f_w.lower_bound( r.best );
    sol.path = std::move( r.best_path );
    return( std::nullopt );
    }
   return( r.st.expanded - before );
   };
  if( ! deepen( bound , f_w.key( Cost( 0 ) , h0 ) , f_options , iterate ,
                r.cut , iteration ) )
   sol.status = Status::unsolvable;
  r.st.one_worker();
  r.st.seconds = clock.seconds();
  sol.stats = std::move( r.st );
  obs.on_finish();
  return( sol );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the state of a search: the path, the next bound and the counters
 struct Run {

  const D & d;                                    ///< the Domain
  detail::SearchBudget budget;                    ///< the limits
  std::vector< State > path;                      ///< the path from s0
  CutoffHistogram< Cost > cut;                    ///< the f pruned
  Cost cost{};                                    ///< the cost of a goal
  bool bnb = false;                               ///< goes on at a goal
  Cost best{};                                    ///< the incumbent if bnb
  std::vector< State > best_path;                 ///< its path
  bool stop = false;                              ///< a limit is reached
  SearchStats st;                                 ///< the counters
  const Weight< Cost > & w;                       ///< the weight
  ADS_NO_UNIQUE_ADDRESS observer_ref< Observer > obs;  ///< the observer
  bool bpmx;                                      ///< BPMX on the successors
  struct Kid {                                    ///< a successor (BPMX)
   State s;
   Cost c;
   Cost h;
   std::uint8_t op;
   };
  std::vector< std::vector< Kid > > kids;         ///< those of each depth

  Run( const D & domain , const detail::SearchBudget & limits ,
       const Weight< Cost > & x , Observer & o , bool b )
   : d( domain ) , budget( limits ) , w( x ) , obs( o ) , bpmx( b ) {}

  // the depth-first search below u, of cost g and heuristic h with
  // g + h within the bound, generated by the operator op; true if a goal is
  // found, the path then ending at it
  bool dfs( const State & u , Cost g , Cost h , std::uint8_t op ,
            Cost bound ) {
   if( d.is_goal( u ) ) {
    if( ! bnb ) {
     cost = g;
     obs.on_solution( 0 , g );
     return( true );
     }
    if( g < best ) {                    // a better incumbent, and on
     best = g;
     best_path = path;
     obs.on_solution( 0 , g );
     }
    return( false );
    }
   if( budget.exhausted( st.expanded ) ) {
    stop = true;
    return( false );
    }
   ++st.expanded;
   obs.on_expand( 0 , u , g , h , w.key( g , h ) ,
                  path.size() >= 2 ? & path[ path.size() - 2 ] : nullptr );
   bool found = false;
   const auto child = [ & ]( const State & v , Cost c , Cost hv ,
                             std::uint8_t opv ) {
    ++st.generated;
    // u is the last state of path, which the lambda names in place of
    // u, so as not to capture it
    if constexpr( observes< Observer > )
     obs.on_generate( 0 , v , & path.back() , g + c , hv );
    // a dead end, cut for good: with an integer Cost, g + h would overflow
    if constexpr( ! std::numeric_limits< Cost >::has_infinity )
     if( hv == infinite_cost< Cost >() )
      return;
    const Cost k = w.key( g + c , hv );
    if( k > bound ) {                            // cut: a candidate bound
     cut.add( k );
     return;
     }
    if( bnb && w.prunes( g + c , hv , best ) )   // not below the incumbent
     return;
    path.push_back( v );
    st.stored = std::max< std::uint64_t >( st.stored , path.size() );
    if( dfs( v , g + c , hv , opv , bound ) )
     found = true;
    else
     path.pop_back();
    };
   if( bpmx )
    return( dfs_bpmx( u , g , h , op , bound , child , found ) );
   if constexpr( OperatorDomain< D > )
    for_each_tree_child( d , u , h , op , [ & ]( const State & v , Cost c ,
                                                 Cost hv , std::uint8_t opv ) {
     if( ! found && ! stop )
      child( v , c , hv , opv );
     } );
   else
    for_each_expanded_successor( d , u , h , [ & ]( const State & v ,
                                                    Cost c , Cost hv ) {
     if( found || stop )
      return;
     if( ( path.size() >= 2 ) && ( v == path[ path.size() - 2 ] ) ) {
      ++st.generated;                            // back to the parent
      if constexpr( observes< Observer > )
       obs.on_generate( 0 , v , & path.back() , g + c , hv );
      return;
      }
     child( v , c , hv , no_op );
     } );
   return( found );
   }

  // the successors of u with BPMX: all generated first, then u cut if the
  // largest h( v ) - c( u , v ) lifts its f above the bound, else each
  // successor searched with h( v ) lifted to h( u ) - c( u , v ) at least
  template< class Child >
  bool dfs_bpmx( const State & u , Cost g , Cost h , std::uint8_t op ,
                 Cost bound , Child & child , const bool & found ) {
   const std::size_t depth = path.size() - 1;
   if( kids.size() <= depth )
    kids.resize( depth + 1 );
   std::vector< Kid > & ks = kids[ depth ];
   ks.clear();
   if constexpr( OperatorDomain< D > )
    for_each_tree_child( d , u , h , op , [ & ]( const State & v , Cost c ,
                                                 Cost hv , std::uint8_t opv ) {
     ks.push_back( Kid{ v , c , hv , opv } );
     } );
   else
    for_each_expanded_successor( d , u , h , [ & ]( const State & v ,
                                                    Cost c , Cost hv ) {
     if( ( path.size() >= 2 ) && ( v == path[ path.size() - 2 ] ) ) {
      ++st.generated;                            // back to the parent
      if constexpr( observes< Observer > )
       obs.on_generate( 0 , v , & path.back() , g + c , hv );
      return;
      }
     ks.push_back( Kid{ v , c , hv , no_op } );
     } );
   Cost hu = h;
   for( const Kid & k : ks )
    if( ( k.h < infinite_cost< Cost >() ) && ( k.h > hu + k.c ) )
     hu = k.h - k.c;
   if( w.key( g , hu ) > bound ) {               // u cut by its successors
    st.generated += ks.size();
    if constexpr( observes< Observer > )
     for( const Kid & k : ks )
      obs.on_generate( 0 , k.s , & path.back() , g + k.c , k.h );
    cut.add( w.key( g , hu ) );
    return( false );
    }
   // by index and by copy, since the search below may grow kids
   for( std::size_t i = 0 ; i < kids[ depth ].size() ; ++i ) {
    if( stop )
     break;
    const Kid k = kids[ depth ][ i ];
    child( k.s , k.c , hu > k.h + k.c ? Cost( hu - k.c ) : k.h , k.op );
    if( found )
     return( true );                             // a goal below k
    }
   return( false );
   }

  };  // end( struct( Run ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const D & f_domain;                                 ///< the Domain
 IDAOptions f_options;                               ///< the options
 Weight< Cost > f_w;                                 ///< the weight
 ADS_NO_UNIQUE_ADDRESS ObserverSlot< Observer > f_obs;  ///< the observer
 const std::atomic< bool > * f_stop = nullptr;       ///< the stop, if any

 };  // end( class( IDAStar ) )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// searches a Domain with IDA*

template< Domain D >
[[nodiscard]] Solution< state_t< D > , cost_t< D > > idastar(
 const D & domain , const IDAOptions & options = {} )
{
 return( IDAStar< D >( domain , options ).solve() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// searches a Domain by the depth-first search bounded by f not above
/// bound [see IDAStar::solve( Cost )]

template< Domain D >
[[nodiscard]] Solution< state_t< D > , cost_t< D > > cost_bounded_dfs(
 const D & domain , cost_t< D > bound , const SearchOptions & options = {} )
{
 return( IDAStar< D >( domain , options ).solve( bound ) );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_IDAStar */

/*--------------------------------------------------------------------------*/
/*--------------------------- End File IDAStar.h ---------------------------*/
/*--------------------------------------------------------------------------*/
