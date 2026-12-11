/*--------------------------------------------------------------------------*/
/*--------------------- File SelfSplitBranchAndBound.h ---------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for SelfSplitBranchAndBound, the parallel Branch-and-Bound
 * (B&B) whose workers share nothing but the nodes of a first sampling of
 * the tree, as in the SelfSplit of Fischetti, Monaci and Salvagnin (2014).
 * The problem, the options and the Solution are those of BranchAndBound.h
 * and ParallelBranchAndBound.h, and the design is discussed in
 * docs/branch-and-bound.md.
 *
 * The search is the following, with the notation of the page "Parallel
 * branch-and-bound" of the documentation and the procedures of the
 * sequential search [see BranchAndBound.h]; \f$ \sigma \f$ is the number of
 * open nodes per worker at which the sampling stops (split, 4 if 0):
 *
 * \code{.unparsed}
 *  1  procedure SELFSPLIT(R)
 *  2     Q ← R;  z ← the given incumbent, or ∞     ▷ the sampling, by worker 0
 *  3     while p > 1 and Q ≠ ∅ and |Q| < σ p do
 *  4        if a limit is reached then break
 *  5        if PRUNABLE(the least bound of Q) then
 *  6           the nodes of Q are leaves (pruned);  Q ← ∅;  break
 *  7        n ← the first node of Q, removed;  Q ← Q ∪ PROCESS(n)
 *  8     if p > 1, split_dive and Q ≠ ∅ then         ▷ the dive, by worker 0
 *  9        n ← a copy of the first node of Q
 * 10        while n ≠ nil and no limit is reached do
 * 11           n ← the child of PROCESS(n) of least estimate, or nil
 * 12     for k = 0, 1, ..., while Q ≠ ∅ do           ▷ the split
 * 13        add the first node of Q, removed, to R_(k mod p)
 * 14     in parallel, on each worker i = 0, ..., p − 1 do
 * 15        S_i ← B&B(R_i) on the evaluator of i, from the incumbent z, with
 *              its share of the node limit and the time left, pruning also
 *              by the incumbent of all the workers if split_shared
 * 16     z ← min(z, the values of the S_i), the node of the least i on ties
 * 17     return z, its node, the leaves of the sampling and of the S_i, and
 *           the least of their bounds
 * \endcode
 *
 * Without split_shared the workers neither share the incumbent nor exchange
 * nodes between lines 14 and 15, and the nodes of line 13 are those of the
 * sampling in the order of the selection; hence, the outcome depends only
 * on \f$ \sigma \f$ and on \f$ p \f$, provided that the evaluation of a
 * node by a worker depends only on the node and on the nodes evaluated by
 * that worker before. The sampling uses the selection of the options, with
 * best-first in place of plunging, and the search is correct since the
 * subsets of the nodes of the split cover what the sampling left open. The
 * dive of lines 8 to 11 (the estimate of a child being that of the
 * problem, if it gives one, and its bound otherwise) gives the workers an
 * incumbent to start from: a best-first sampling seldom reaches a leaf, and
 * a worker whose subtrees do not hold the optimum evaluates, without an
 * incumbent, each of their nodes whose bound is better than the best value
 * in them, which on the knapsack were up to 850 times the nodes of the
 * sequential search (at most 2.8 times with the dive). The nodes of the
 * dive are evaluated again by the worker whose subtree holds them, and both
 * evaluations are counted. One worker has nothing to split, and it gets R
 * with neither the sampling nor the dive, so that it evaluates the nodes of
 * the sequential search.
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

#ifndef __PBeFS_SelfSplitBranchAndBound
 #define __PBeFS_SelfSplitBranchAndBound
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <atomic>

#include <exception>

#include <mutex>

#include <optional>

#include <utility>

#include <variant>

#include <vector>

#include "PBeFS/bnb/ParallelBranchAndBound.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------- CLASS SelfSplitBranchAndBound ----------------------*/
/*--------------------------------------------------------------------------*/
/// the parallel B&B by a split of the tree after a sampling
/** The tree is first explored sequentially (the *sampling*), by the
 * selection of the options and without dives, until the open nodes are split
 * per worker (4 if 0) or the tree is solved. The open nodes are then
 * extracted in the order of the selection, the \f$ k \f$-th going to the
 * worker \f$ k \bmod p \f$, and each worker searches the subtrees of its
 * nodes sequentially [see BranchAndBoundSearch], with its own evaluator, its
 * own incumbent (starting from that of the sampling, which with split_dive
 * ends with a dive to a leaf) and its share of the node limit. The Solution
 * has the best incumbent of the workers (that of the lowest worker among
 * equal values), the least of their bounds, and their leaves and counters
 * together with those of the sampling.
 *
 * The workers neither share the incumbent nor exchange nodes, and
 * therefore the outcome depends only on split and on the number p of the
 * workers, provided that the evaluation of a node by a worker depends only
 * on the node and on the nodes that worker evaluated before; the sampling
 * is done once, by the evaluator of the worker 0. The price is the balance
 * of the load, which is that of the subtrees of the split, and an
 * incumbent found by a worker that does not prune the nodes of the others.
 * With split_shared the workers prune also by the best incumbent of all of
 * them, read at each extraction, at the price of the determinism: the
 * value is still the optimum, but the nodes evaluated, and the node of the
 * optimum among equal values, depend on the timing. As in the deterministic
 * search, the time limit makes the end depend on the timing.
 * Observer is called at the events of the sampling, by the worker 0, and at
 * those of the search of each worker on its part, with its index [see
 * SearchObserver.h and NestedObserver]. */

template< BranchAndBound P , ADS::WorkerExecutor Executor = ADS::ThreadPool ,
          class Observer = NullObserver >
class SelfSplitBranchAndBound {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using Node = typename P::node_type;            ///< the node type
 using Value = bb_value_t< P >;                 ///< the value type
 using Options = BasicParallelBBOptions< Value >; ///< the options
 using Leaf = BBLeaf< Node , Value >;           ///< the leaf type
 using SolutionT = BBSolution< Node , Value >;  ///< the solution type

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the problem (which must outlive the search)

 explicit SelfSplitBranchAndBound( const P & problem ,
                                   const Options & options = {} )
  : f_p( problem ) , f_options( options ) {
  f_options.normalize();
  if( f_options.split == 0 )
   f_options.split = 4;
  }

/*------------------------- OTHER INITIALIZATIONS --------------------------*/
 /// sets the Executor that runs the workers, which must outlive the
 /// searches; without it, each search builds one of as many threads as
 /// there are workers

 void set_executor( Executor & ex ) noexcept { f_ex = &ex; }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the observer of the searches, which must outlive them

 void set_observer( Observer & o ) noexcept { f_obs.set( o ); }

/*-------------------------------- SOLVING ---------------------------------*/
 /// searches the tree from the root, returning the Solution

 [[nodiscard]] SolutionT solve( void ) const {
  return( run( std::nullopt ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// searches the subtrees of the given nodes, returning the Solution [see
 /// BranchAndBoundSearch::solve()]

 [[nodiscard]] SolutionT solve( std::vector< Leaf > seeds ) const {
  return( run( std::move( seeds ) ) );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 using Item = typename BBQueue< Node , Value >::Item;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 SolutionT run( std::optional< std::vector< Leaf > > seeds ) const
 {
  using Tr = BBValueTraits< Value >;
  const Value inf = Tr::infinity();
  const Options & o = f_options;
  const unsigned p = o.threads;
  const bool sample = p > 1;        // one worker has nothing to split
  Stopwatch clock;
  Observer & obs = f_obs.get( "SelfSplitBranchAndBound" );
  obs.on_start( p );

  // the sampling, by the evaluator of the worker 0
  SolutionT sol;
  BBStats & st = sol.stats;
  const Selection sel = o.selection == Selection::plunging ?
                        Selection::best_first : o.selection;
  BBQueue< Node , Value > q( sel );
  const auto push = [ & ]( Item && it ) {
   const Value key = detail::bb_key( f_p , it.node , it.bound , it.depth ,
                                      sel );
   q.push( std::move( it.node ) , it.bound , it.depth , key );
   st.max_open = std::max( st.max_open , q.size() );
   };
  for( auto & l : detail::bb_starts( f_p , std::move( seeds ) ) )
   push( Item{ std::move( l.node ) , l.bound , l.depth } );

  Value inc = o.incumbent ? detail::bb_signed< P >( *o.incumbent ) : inf;
  std::optional< Node > inc_node;
  detail::BBFrontier< Node , Value > fr( o );
  bool limit = false , late = false;
  // the evaluator of the sampling, kept until the split, which gives it
  // the nodes going to the other workers [see BBEvaluator]
  std::optional< decltype( detail::bb_worker( f_p , 0u ) ) > w0;
  std::optional< BBError< Node > > abort;      // a failed evaluation
  try {
   auto & w = w0.emplace( detail::bb_worker( f_p , 0u ) );
   const auto improve = [ & ]( Value v , const Node & n ) {
    if( v >= inc )
     return( false );
    inc = v;
    inc_node = n;
    if( o.on_incumbent )
     o.on_incumbent( detail::bb_signed< P >( v ) );
    return( true );
    };
   std::vector< Item > kids;
   while( sample && ! q.empty() && ( q.size() < o.split * p ) ) {
    if( o.node_limit && ( st.evaluated >= o.node_limit ) ) {
     limit = true;
     break;
     }
    if( ( o.time_limit > 0 ) && ( clock.seconds() >= o.time_limit ) ) {
     limit = late = true;
     break;
     }
    if( detail::bb_prunable< P >( q.best_bound() , inc , o ) ) {
     st.pruned_extracted += fr.add( q , BBLeafKind::pruned );
     break;                            // nothing can improve
     }
    Item it = q.pop();
    kids.clear();
    detail::bb_process< P >( it.node , it.bound , it.depth , w ,
                             [ & ] { return( inc ); } , improve ,
                             [ & ]( Node && c , Value b , unsigned d ) {
                              kids.push_back( Item{ std::move( c ) , b ,
                                                    d } );
                              } , o , st , fr , obs , 0u );
    for( Item & k : kids )
     push( std::move( k ) );
    }

   // the dive, from a copy of the first open node: its leaves are not
   // leaves of the search, whose open nodes still cover them
   if( sample && o.split_dive && ( o.mode != BBMode::enumerate ) &&
       ! limit && ! q.empty() &&
       ! detail::bb_prunable< P >( q.best_bound() , inc , o ) ) {
    detail::BBFrontier< Node , Value > none( false );
    const Item & top = q.top();
    Item d{ Node( top.node ) , top.bound , top.depth };
    for( ;; ) {
     if( o.node_limit && ( st.evaluated >= o.node_limit ) )
      break;
     if( ( o.time_limit > 0 ) && ( clock.seconds() >= o.time_limit ) )
      break;
     kids.clear();
     detail::bb_process< P >( d.node , d.bound , d.depth , w ,
                              [ & ] { return( inc ); } , improve ,
                              [ & ]( Node && c , Value b , unsigned dp ) {
                               kids.push_back( Item{ std::move( c ) , b ,
                                                     dp } );
                               } , o , st , none , obs , 0u );
     if( kids.empty() )
      break;
     std::size_t c = 0;
     Value best = inf;
     for( std::size_t j = 0 ; j < kids.size() ; ++j ) {
      const Value e = detail::bb_key( f_p , kids[ j ].node , kids[ j ].bound ,
                                      kids[ j ].depth ,
                                      Selection::best_estimate );
      if( ( j == 0 ) || ( e < best ) ) {
       c = j;
       best = e;
       }
      }
     d = std::move( kids[ c ] );
     }
    }
  }
  catch( detail::BBAbortSignal< Node > & a ) {   // no split: all open
   abort.emplace( std::move( a.error ) );
   limit = true;
   }

  // the split: the k-th open node, in the order of the selection, to the
  // worker k mod p, unless a limit or the incumbent ends the search here
  std::vector< std::vector< Leaf > > part( p );
  if( ! limit && ! q.empty() &&
      detail::bb_prunable< P >( q.best_bound() , inc , o ) )
   st.pruned_extracted += fr.add( q , BBLeafKind::pruned );
  std::uint64_t rest = 0;                       // the evaluations left
  double time = 0;                              // the time left
  if( o.node_limit && ! limit )
   rest = o.node_limit - st.evaluated;
  if( ( o.time_limit > 0 ) && ! limit ) {
   time = o.time_limit - clock.seconds();
   if( time <= 0 )
    limit = late = true;
   }
  if( ! limit )
   for( std::size_t k = 0 ; ! q.empty() ; ++k ) {
    Item it = q.pop();
    const unsigned i = unsigned( k % p );
    if( o.node_limit && ( share( rest , p , i ) == 0 ) ) {
     limit = true;                      // a node left open by the limit
     fr.add( std::move( it.node ) , it.bound , it.depth , BBLeafKind::open );
     }
    else {
     if( i != 0 )
      detail::bb_share( *w0 , std::as_const( it.node ) );
     part[ i ].push_back( Leaf{ std::move( it.node ) ,
                                detail::bb_signed< P >( it.bound ) ,
                                it.depth , BBLeafKind::open } );
     }
    }
  w0.reset();
  fr.add( q , BBLeafKind::open );        // left open by a limit
  st.evaluated_by.assign( p , 0 );
  st.evaluated_by[ 0 ] = st.evaluated;

  // the workers, each with its share of the limits and an incumbent that
  // calls on_incumbent only when it improves on all of them, and that with
  // split_shared prunes the nodes of all of them; the first exception of a
  // worker ends the others at their next extraction, where they read the
  // shared incumbent, and so does a failed evaluation, by the stop of
  // their searches
  std::vector< std::optional< SolutionT > > out( p );
  std::mutex m;
  BBIncumbent< std::monostate , Value > best( inc );   // the best value
  std::exception_ptr error;
  std::atomic< bool > failed{ false };
  std::atomic< bool > halt{ false };    // an evaluation failed
  struct Failed {};                     // thrown to end a worker
  run_workers( f_ex , p , [ & ]( unsigned i ) {
   if( part[ i ].empty() )
    return;
   try {
    BasicBBOptions< Value > wo = o;
    if( Tr::finite( inc ) )
     wo.incumbent = detail::bb_signed< P >( inc );
    wo.node_limit = o.node_limit ? share( rest , p , i ) : 0;
    wo.time_limit = time;
    wo.on_bound = nullptr;             // a worker leaves out the others
    wo.on_incumbent = [ & ]( Value v ) {
     ( void ) best.template improve< P >( detail::bb_signed< P >( v ) ,
                                          std::monostate() , o );
     };
    const bool shared = o.split_shared || ( o.mode == BBMode::decide );
    wo.shared_incumbent = [ & , shared ] {
     if( failed.load( std::memory_order_relaxed ) )
      throw( Failed() );
     if( shared )
      return( detail::bb_signed< P >( best.value() ) );
     return( o.shared_incumbent ? o.shared_incumbent()
                                : detail::bb_signed< P >( Tr::infinity() ) );
     };
    NestedObserver< Observer > nested( obs );
    BranchAndBoundSearch< P , NestedObserver< Observer > > b( f_p , wo , i );
    b.set_observer( nested );
    b.set_stop( & halt );
    out[ i ] = b.solve( std::move( part[ i ] ) );
    if( out[ i ]->error )
     halt.store( true , std::memory_order_relaxed );
    }
   catch( ... ) {
    std::lock_guard< std::mutex > guard( m );
    if( ! error )
     error = std::current_exception();
    failed.store( true , std::memory_order_relaxed );
    }
   } );
  if( error )
   std::rethrow_exception( error );

  // the merge, in the order of the workers
  Value low = std::min( inc , fr.low );
  Value closed = fr.closed;
  fr.template take< P >( sol.frontier );
  for( unsigned i = 0 ; i < p ; ++i ) {
   if( ! out[ i ] )
    continue;
   SolutionT & s = *out[ i ];
   if( s.node && ( detail::bb_signed< P >( s.value ) < inc ) ) {
    inc = detail::bb_signed< P >( s.value );
    inc_node = std::move( s.node );
    }
   low = std::min( low , detail::bb_signed< P >( s.bound ) );
   closed = std::min( closed , detail::bb_signed< P >( s.closed_bound ) );
   if( s.status == BBStatus::time_limit )
    limit = late = true;
   else
    if( s.status == BBStatus::node_limit )
     limit = true;
   if( s.error && ! abort )            // the first in the order of the
    abort = std::move( s.error );      // workers

   st.add( s.stats );                    // which appends its evaluations
   st.evaluated_by.pop_back();
   st.evaluated_by[ i ] += s.stats.evaluated;
   sol.frontier.insert( sol.frontier.end() ,
                        std::make_move_iterator( s.frontier.begin() ) ,
                        std::make_move_iterator( s.frontier.end() ) );
   }

  if( limit )
   sol.status = late ? BBStatus::time_limit : BBStatus::node_limit;
  else
   sol.status = detail::bb_status< P >( inc , o );
  sol.node = std::move( inc_node );
  if( Tr::finite( inc ) )
   sol.value = detail::bb_signed< P >( inc );
  low = std::min( low , inc );
  sol.bound = detail::bb_signed< P >( low );
  sol.gap = Tr::finite( inc ) && Tr::finite( low ) ? Value( inc - low )
                                                   : inf;
  sol.closed_bound = detail::bb_signed< P >( closed );
  detail::bb_set_abort( sol , std::move( abort ) );
  st.seconds = clock.seconds();
  obs.on_finish();
  return( sol );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the evaluations of the worker i of p out of the rest of the node limit

 static std::uint64_t share( std::uint64_t rest , unsigned p , unsigned i )
  noexcept {
  return( rest / p + ( i < rest % p ? 1 : 0 ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const P & f_p;                                       ///< the problem
 Options f_options;                           ///< the options
 Executor * f_ex = nullptr;                   ///< given, or nullptr
 [[no_unique_address]] ObserverSlot< Observer > f_obs;  ///< the observer

 };  // end( class( SelfSplitBranchAndBound ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_SelfSplitBranchAndBound */

/*--------------------------------------------------------------------------*/
/*------------------- End File SelfSplitBranchAndBound.h -------------------*/
/*--------------------------------------------------------------------------*/
