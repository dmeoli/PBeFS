/*--------------------------------------------------------------------------*/
/*--------------------- File StealingBranchAndBound.h ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for StealingBranchAndBound, the parallel Branch-and-Bound
 * (B&B) whose workers keep the children they generate in a queue of their
 * own and take about half of the queue of another worker only when theirs is
 * empty, i.e., by work stealing. The problem, the options and the Solution
 * are those of BranchAndBound.h and ParallelBranchAndBound.h, and the
 * design is discussed in docs/branch-and-bound.md.
 *
 * The search is the following, with the notation of the page "Parallel
 * branch-and-bound" of the documentation, the procedures of the sequential
 * search [see BranchAndBound.h] and DIVE of the parallel ones [see
 * ParallelBranchAndBound.h]; each worker \f$ i \f$ has a queue
 * \f$ Q_i \f$ in the frontier of work stealing of ADS:
 *
 * \code{.unparsed}
 *  1  procedure STEALING(R)
 *  2     the k-th node of R in Q_(k mod p)
 *  3     in parallel, on each worker i = 0, ..., p − 1 do
 *  4        d ← nil
 *  5        loop
 *  6           if d ≠ nil then n ← d;  d ← nil
 *  7           else n ← NEXT(i);  if n = nil then return
 *  8           if a limit is reached then
 *  9              n is a leaf (open);  stop all the workers;  return
 * 10           K ← PROCESS(n)
 * 11           d ← DIVE(K);  push the nodes of K but d in Q_i
 * 12  procedure NEXT(i)
 * 13     if Q_i ≠ ∅ and PRUNABLE(the least bound of Q_i) then
 * 14        the nodes of Q_i are leaves (pruned);  Q_i ← ∅
 * 15     if Q_i ≠ ∅ then return the first node of Q_i, removed
 * 16     loop
 * 17        if stopped, or no worker holds a node or works on one, return nil
 * 18        v ← a worker ≠ i at random
 * 19        if Q_v holds two nodes at least then
 * 20           move about half of them, but the first, to Q_i
 * 21           if some were moved, return the first node of Q_i, removed
 * 22        wait a little
 * \endcode
 *
 * Lines 15 to 22 are the extraction of the frontier, whose test of the end
 * at line 17 counts the workers that hold a node or work on one and the
 * thieves that are trying a steal, and is therefore exact; the owner of a
 * queue extracts from it with no lock, and a thief waits for the next
 * operation of the victim, i.e., at most the evaluation of a node. A worker
 * steals only when its own queue is empty (line 16), and therefore it stays
 * in its own part of the tree; the selection is then best-first within
 * each queue only.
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

#ifndef __PBeFS_StealingBranchAndBound
 #define __PBeFS_StealingBranchAndBound
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <cstdint>

#include <exception>

#include <memory>

#include <mutex>

#include <optional>

#include <utility>

#include <vector>

#include "ADS/Portable.h"

#include "PBeFS/bnb/ParallelBranchAndBound.h"

#include "PBeFS/core/Pools.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS StealingBranchAndBound ----------------------*/
/*--------------------------------------------------------------------------*/
/// the parallel B&B by work stealing
/** Each worker extracts the nodes from its own queue and pushes there the
 * children it generates (with depth-first or plunging, the child that dives
 * is kept), so that a worker goes on in the part of the tree where it is,
 * which is what matters when moving a worker from a node to a distant one
 * costs (e.g., when the evaluator of a worker keeps the changes along the
 * path from the root to its last node). The queues are those of the
 * frontier of work stealing of ADS: the owner of a queue extracts its nodes
 * in the exact order of the selection, with no lock, and a worker whose
 * queue is empty steals about half of the queue of another one, drawn at
 * random, the half that keeps out the best node of the victim. The
 * selection is then best-first within each queue only, and the order of
 * extraction may be farther from the sequential one than that of
 * SharedBranchAndBound. The incumbent is shared, and the search ends when
 * no worker holds a node nor works on one, which the frontier tells; the
 * counter sent of the statistics holds the steals. The nodes have to be
 * copyable with moves that do not throw, since a steal moves them to the
 * thief.
 * With BasicBBOptions::lazy_children and a lazy evaluator, a queue holds,
 * for each node branched by its worker, only its next child that survives,
 * with the node and its cursor, as the sequential search does [see
 * BranchAndBoundSearch], and the dive is not used: a steal takes about
 * half of these children, each with the cursor on the children after it,
 * so that the thief goes on with the siblings of the children it stole
 * and the victim keeps those of the rest, with no change to the frontier
 * (the bound of a child covers its siblings). With 1 worker the search
 * evaluates then the nodes that the sequential one evaluates.
 * Observer is called at the evaluations, the branchings, the prunings and
 * the incumbents [see SearchObserver.h], with the index of the worker; the
 * deques are not seen. With BasicParallelBBOptions::steal_group
 * \f$ g > 1 \f$, the workers are in groups of \f$ g \f$ consecutive
 * indices (the sockets, when the workers are pinned in the order of the
 * CPUs and each socket has \f$ g \f$ of them), and a thief tries the
 * other workers of its group first: \f$ g - 1 \f$ attempts on them, in
 * turn from one drawn at random, then one on a worker drawn among all, and
 * so on [see ADS::StealingFrontier::pop()]; the choice of the victims
 * changes which queue is tried, never what a steal takes nor the test of
 * the end. */

template< BranchAndBound P , ADS::WorkerExecutor Executor = ADS::ThreadPool ,
          class Observer = NullObserver >
class StealingBranchAndBound {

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

 explicit StealingBranchAndBound( const P & problem ,
                                  const Options & options = {} )
  : f_p( problem ) , f_options( options ) {
  detail::bb_check_options( f_options , "StealingBranchAndBound" );
  f_options.normalize();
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
 /// BranchAndBoundSearch::solve()]; the node \f$ i \f$ goes to the worker
 /// \f$ i \bmod p \f$

 [[nodiscard]] SolutionT solve( std::vector< Leaf > seeds ) const {
  return( run( std::move( seeds ) ) );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 // the evaluator of a worker, the cursor on the children it makes and a
 // node branched with lazy_children [see detail::BBLazyParent]
 using W = decltype( detail::bb_worker( std::declval< const P & >() ,
                                        0u ) );
 using Cursor = decltype( detail::bb_children< P >(
                           std::declval< W & >() ,
                           std::declval< const Node & >() ) );
 using Parent = detail::BBLazyParent< Node , Value , Cursor >;

 // a node in a queue: the node, its depth and its trail (null unless the
 // moves are counted), its bound being the bound of the pair; with
 // lazy_children, also its own bound and its parent, if any, whose
 // children after it are not built yet and are covered by the bound of
 // the pair (a pair is copied when stolen, hence the shared pointer, but
 // a parent belongs to one pair at a time)
 struct Held {
  Node node;          // the node
  unsigned depth;     // its depth in the tree
  BBTrailPtr t;       // its trail
  Value own;          // its own bound, with lazy_children
  std::shared_ptr< Parent > parent;   // ... its parent
  };

 // the order of the selection: the key, then the push, reversed (the last
 // pushed first) unless first in, first out
 using Order = std::pair< Value , std::uint64_t >;

 using Frontier = StealPool< Order , Value , Held , std::less<> >;
 using Item = typename BBQueue< Node , Value >::Item;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 SolutionT run( std::optional< std::vector< Leaf > > seeds ) const
 {
  const Value inf = BBValueTraits< Value >::infinity();
  const unsigned p = f_options.threads;
  Stopwatch clock;
  Observer & obs = f_obs.get( "StealingBranchAndBound" );
  obs.on_start( p );
  const Value start = f_options.incumbent ?
                      detail::bb_signed< P >( *f_options.incumbent ) : inf;
  Shared sh( p , start , f_options.seed );

  std::vector< std::unique_ptr< Worker > > w( p );
  for( unsigned i = 0 ; i < p ; ++i )
   w[ i ] = std::make_unique< Worker >( *this , sh , i , clock );
  std::size_t n = 0;
  const bool track = f_options.locality.select || f_options.locality.count;
  for( auto & l : detail::bb_starts( f_p , std::move( seeds ) ) ) {
   const unsigned d = l.depth;
   w[ n++ % p ]->push( Item{ std::move( l.node ) , l.bound , d } ,
                       track ? bb_trail( nullptr , d ) : nullptr );
   }

  // a failed evaluation stops the queues, as a limit does
  std::exception_ptr error;
  std::mutex error_m;
  const auto body = [ & ]( std::size_t i ) {
   if( ! ADS::isRunCaller() )
    pin_worker( unsigned( i ) );
   try {
    w[ i ]->run();
    }
   catch( const detail::BBAbortSignal< Node > & ) {
    std::lock_guard< std::mutex > guard( error_m );
    if( ! error )
     error = std::current_exception();
    sh.frontier.stop();
    }
   };
  if( f_ex )
   sh.frontier.run( *f_ex , body );
  else {
   Executor ex( p );
   sh.frontier.run( ex , body );
   }

  // the nodes left open by a limit bound the optimum too
  SolutionT sol;
  detail::BBFrontier< Node , Value > fr( f_options );
  for( auto & x : w ) {
   sol.stats.add( x->f_st );
   fr.merge( std::move( x->f_fr ) );
   if( x->f_dive )
    fr.add( std::move( x->f_dive->node ) , x->f_dive->bound ,
            x->f_dive->depth , BBLeafKind::open );
   }
  sh.frontier.leftovers( [ & ]( auto && e ) {
   if( ! e.item.parent ) {
    fr.add( std::move( e.item.node ) , e.bound , e.item.depth ,
            BBLeafKind::open );
    return;
    }
   detail::bb_lazy_drop< P >( std::move( e.item.node ) , e.item.own ,
                              e.bound , e.item.depth , e.item.parent.get() ,
                              BBLeafKind::open ,
                              [ & ] { return( sh.inc.value() ); } ,
                              []( Value , const Node & ) { return( false ); } ,
                              f_options , sol.stats , fr , obs , 0 );
   } );
  sol.stats.sent = sh.frontier.steals();
  fr.low = std::max( fr.low , sh.sb.load() );
  detail::bb_finish< P >( sol , sh.inc , fr , sh.limit.load() ,
                          sh.time.load() , f_options ,
                          detail::bb_abort_of< Node >( error ) );
  if( sol.bound_proven() )
   sh.rep.template offer< P >( detail::bb_signed< P >( sol.bound ) ,
                               f_options.on_bound );
  sol.stats.seconds = clock.seconds();
  obs.on_finish();
  return( sol );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the data shared by the workers

 struct Shared {

  Shared( unsigned np , Value z , std::uint64_t seed )
   : frontier( np , seed ) , inc( z ) , board( np ) {}

  Frontier frontier;                            // the queues
  BBIncumbent< Node , Value > inc;              // the incumbent
  // the shared bound, the greatest read (in the minimization)
  struct SB {
   std::mutex m;
   Value v = - BBValueTraits< Value >::infinity();
   Value load( void ) {
    std::lock_guard< std::mutex > guard( m );
    return( v );
    }
   Value raise( Value x ) {
    std::lock_guard< std::mutex > guard( m );
    v = std::max( v , x );
    return( v );
    }
   } sb;
  detail::BBBoundBoard< Value > board;          // the slots of on_bound
  detail::BBBoundReport< Value > rep;           // the bounds of on_bound
  alignas( cache_line ) std::atomic< std::uint64_t > evaluated{ 0 };
  std::atomic< bool > limit{ false };           // stopped by a limit
  std::atomic< bool > time{ false };            // ... the time limit
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // a worker: its counters, its dive and its leaves; its queue is in the
 // frontier

 struct alignas( cache_line ) Worker {

  Worker( const StealingBranchAndBound & a , Shared & s , unsigned i ,
          const Stopwatch & c )
   : f_a( a ) , f_sh( s ) , f_id( i ) , f_clock( c ) ,
     f_fifo( a.f_options.selection == Selection::breadth_first ) ,
     f_deep( a.f_options.ties_by_depth &&
             ( a.f_options.selection != Selection::depth_first ) ) ,
     f_fr( a.f_options ) ,
     f_track( a.f_options.locality.select || a.f_options.locality.count ) ,
     f_group( a.f_options.steal_group ) ,
     f_x( ADS::splitmix64( a.f_options.seed + i ) ) {}

  // the main loop
  void run( void ) {
   auto w = detail::bb_worker( f_a.f_p , f_id );
   const auto & o = f_a.f_options;
   const auto inc = [ & ] { return( f_sh.inc.value() ); };
   const auto improve = [ & ]( Value v , const Node & n ) {
    return( f_sh.inc.template improve< P >( v , n , o ) );
    };
   const std::size_t period = std::max( o.bound_period , std::size_t( 1 ) );
   std::uint64_t read = 0;                   // the next reading of on_bound
   auto & obs = f_a.f_obs.get( "StealingBranchAndBound" );
   const bool lazy = detail::bb_lazy< P , W >( o );

   for( ;; ) {
    std::optional< Item > it = next();
    if( ! it )
     return;
    if( stop() ) {                     // the node stays open
     if( f_up )
      detail::bb_lazy_drop< P >( std::move( it->node ) , f_own , it->bound ,
                                 it->depth , f_up.get() , BBLeafKind::open ,
                                 inc , improve , o , f_st , f_fr , obs ,
                                 f_id );
     else
      f_fr.add( std::move( it->node ) , it->bound , it->depth ,
                BBLeafKind::open );
     return;
     }

    if( lazy ) {   // the next child, then the next of its parent
     const auto before = f_st.evaluated;
     detail::bb_lazy_process< P >( it->node , std::max( f_own , it->bound ) ,
                                   it->depth , f_cur , std::move( f_up ) ,
                                   w , inc , improve , [ & ] {
                                    const std::uint64_t s = f_seq + 1;
                                    f_seq += detail::bb_lazy_places;
                                    return( s );
                                    } , [ & ]( std::shared_ptr< Parent > & pa ,
                                               Node && c , Value cb ) {
                                    detail::bb_share_lazy( w , pa ,
                                     std::as_const( c ) ,
                                     shallow( pa->depth +
                                              ( pa->keep ? 0 : 1 ) ) );
                                    push_lazy( pa , std::move( c ) , cb );
                                    } , o , f_st , f_fr , obs , f_id );
     f_up.reset();
     if( f_st.evaluated != before ) {
      f_sh.evaluated.fetch_add( 1 );
      if( f_track ) {
       f_st.moved += bb_distance( f_last.get() , f_cur.get() );
       f_last = f_cur;
       }
      }
     report( read , period );
     continue;
     }

    v_kids.clear();
    const auto before = f_st.evaluated;
    detail::bb_process< P >( it->node , it->bound , it->depth , w , inc ,
                             improve , [ & ]( Node && c , Value b ,
                                              unsigned d ) {
                              v_kids.push_back( Item{ std::move( c ) , b ,
                                                      d } );
                              } , o , f_st , f_fr ,
                             obs , f_id );
    if( f_st.evaluated != before ) {   // not a node pruned when extracted
     f_sh.evaluated.fetch_add( 1 );
     if( f_track ) {
      f_st.moved += bb_distance( f_last.get() , f_cur.get() );
      f_last = f_cur;
      }
     }

    const std::size_t k = detail::bb_dive( v_kids , best_bound() , inc() ,
                                           o );
    for( std::size_t j = 0 ; j < v_kids.size() ; ++j ) {
     BBTrailPtr kt = f_track ?
      bb_trail( f_cur , v_kids[ j ].depth ,
                detail::bb_edge_cost( f_a.f_p , v_kids[ j ].node ) ) :
      nullptr;
     if( j == k ) {
      f_dive.emplace( std::move( v_kids[ j ] ) );
      f_dive_t = std::move( kt );
      }
     else {
      if( shallow( v_kids[ j ].depth ) )
       detail::bb_share( w , std::as_const( v_kids[ j ].node ) );
      push( std::move( v_kids[ j ] ) , std::move( kt ) );
      }
     }

    report( read , period );
    }
   }

  // true if a node of depth d pushed in the queue of the worker is shared
  // [see BBEvaluator]: a thief may take it later, when the worker no
  // longer stands where it produced it, so only the nodes above
  // share_depth are, and none with one worker
  [[nodiscard]] bool shallow( unsigned d ) const noexcept {
   return( ( f_a.f_options.threads > 1 ) &&
           ( d < f_a.f_options.share_depth ) );
   }

  // for on_bound, the slot set to the least bound of the nodes of the
  // worker: its queue (the offer not yet claimed included), its dive and
  // its leaves; read is the evaluation of the next reading, every period
  void report( std::uint64_t & read , std::size_t period ) {
   const auto & o = f_a.f_options;
   if( ! ( o.on_bound && ( f_stole || ( f_st.evaluated >= read ) ) ) )
    return;
   f_stole = false;
   read = f_st.evaluated + period;
   f_sh.board.set( f_id , std::min( { best_bound() ,
                                      f_dive ? f_dive->bound
                                       : BBValueTraits< Value >::infinity() ,
                                      f_fr.low } ) );
   if( const auto b = f_sh.board.least() )   // the incumbent after it
    f_sh.rep.template offer< P >( std::min( *b , f_sh.inc.value() ) ,
                                  o.on_bound );
   }

  // pushes a node with its trail in the queue of the worker
  void push( Item && it , BBTrailPtr t = nullptr ) {
   const Value key = detail::bb_key( f_a.f_p , it.node , it.bound ,
                                      it.depth , f_a.f_options.selection );
   const std::uint64_t seq = ++f_seq;
   f_sh.frontier.push( f_id , Order( key , detail::bb_tie( seq , it.depth ,
                                     f_fifo , f_deep ) ) , it.bound ,
                       Held{ std::move( it.node ) , it.depth ,
                             std::move( t ) , it.bound , nullptr } );
   f_st.max_open = std::max( f_st.max_open ,
                             f_sh.frontier.queue( f_id ).size() );
   }

  // pushes the child c of bound cb of pa, with pa, ordered by its own key
  // in the place that PROCESS gives it among the ties, with the bound of
  // pa, which covers the children after it, or with prune_level with its
  // own, which does too
  void push_lazy( std::shared_ptr< Parent > & pa , Node && c ,
                  Value cb ) {
   const auto & o = f_a.f_options;
   const unsigned d = pa->depth + 1;
   const Value b = detail::bb_lazy_cover( *pa , cb , o.prune_level );
   BBTrailPtr t = f_track ? bb_trail( pa->trail , d ,
                                      detail::bb_edge_cost( f_a.f_p , c ) )
                          : nullptr;
   const Value key = detail::bb_key( f_a.f_p , c , cb , d , o.selection );
   const std::uint64_t seq = detail::bb_lazy_seq( *pa );
   auto kept = detail::bb_lazy_kept( pa );
   f_sh.frontier.push( f_id , Order( key , detail::bb_tie( seq , d , f_fifo ,
                                                          f_deep ) ) , b ,
                       Held{ std::move( c ) , d , std::move( t ) , cb ,
                             std::move( kept ) } );
   f_st.max_open = std::max( f_st.max_open ,
                             f_sh.frontier.queue( f_id ).size() );
   }

  // the least bound of the nodes of the queue of the worker, +infinity if
  // there is none
  [[nodiscard]] Value best_bound( void ) const {
   const auto b = f_sh.frontier.min_bound( f_id );
   return( b ? *b : BBValueTraits< Value >::infinity() );
   }

  // the next node: the dive, the best of the queue, or the best of what is
  // stolen; none when the search is over, i.e., when no worker holds a
  // node or a limit is reached; the queue is dropped when none of its
  // nodes can improve the incumbent
  std::optional< Item > next( void ) {
   const Value sb = f_a.f_options.shared_bound ?
                    f_sh.sb.raise( detail::bb_shared_bound< P >(
                                    f_a.f_options ) ) :
                    - BBValueTraits< Value >::infinity();
   if( f_dive ) {
    std::optional< Item > it( std::move( f_dive ) );
    f_dive.reset();
    f_cur = std::move( f_dive_t );
    it->bound = std::max( it->bound , sb );
    return( it );
    }
   if( const auto b = f_sh.frontier.min_bound( f_id ) ;
       b && detail::bb_prunable< P >( std::max( *b , sb ) ,
                                      f_sh.inc.value() , f_a.f_options ) )
    f_st.pruned_extracted += f_sh.frontier.drain( f_id , [ & ]( auto && e ) {
     if( e.item.parent )   // the children built beyond the node itself
      f_st.pruned_extracted += detail::bb_lazy_drop< P >(
        std::move( e.item.node ) , e.item.own , e.bound , e.item.depth ,
        e.item.parent.get() , BBLeafKind::pruned ,
        [ & ] { return( f_sh.inc.value() ); } ,
        []( Value , const Node & ) { return( false ); } , f_a.f_options ,
        f_st , f_fr , f_a.f_obs.get( "StealingBranchAndBound" ) , f_id ) - 1;
     else
      f_fr.add( std::move( e.item.node ) , e.bound , e.item.depth ,
                BBLeafKind::pruned );
     } );
   // for on_bound, a worker whose heaps are empty steals, and the nodes it
   // claims are neither in the queue of their victim nor yet in its own:
   // its slot is first lowered to a bound read on all the slots, at most
   // that of every node open from then on (-infinity if none is read)
   if( f_a.f_options.on_bound ) {
    const auto h = f_sh.frontier.queue( f_id ).halves();
    if( ( h.first == 0 ) && ( h.second == 0 ) ) {
     const auto b = f_sh.board.least();
     f_sh.board.set( f_id , b ? std::min( *b , f_sh.board.get( f_id ) )
                              : - BBValueTraits< Value >::infinity() );
     f_stole = true;
     }
    }
   const auto choose = [ this ]( std::size_t i ) { return( victim( i ) ); };
   auto e = f_group > 1 ? f_sh.frontier.pop( f_id , choose )
                        : f_sh.frontier.pop( f_id );
   if( ! e )
    return( std::nullopt );
   f_cur = std::move( e->item.t );
   f_own = e->item.own;
   f_up = std::move( e->item.parent );
   return( Item{ std::move( e->item.node ) , std::max( e->bound , sb ) ,
                 e->item.depth } );
   }

  // the victim of the next attempt of a steal of the worker i with the
  // groups of steal_group: g - 1 attempts on the other workers of its group,
  // in turn from one drawn at random, then one on a worker at random among
  // all (p for the frontier to draw it)
  std::size_t victim( std::size_t i ) noexcept {
   const std::size_t p = f_sh.frontier.workers();
   const std::size_t g = f_group;
   const std::size_t lo = i / g * g;
   const std::size_t n = std::min( g , p - lo );   // the workers of the group
   const std::size_t t = f_try++ % g;
   if( ( n < 2 ) || ( t == g - 1 ) )
    return( p );
   if( t == 0 ) {
    f_x += 0x9E3779B97F4A7C15ull;
    f_first = std::size_t( ADS::splitmix64( f_x ) % ( n - 1 ) );
    }
   const std::size_t v = lo + ( f_first + t ) % ( n - 1 );
   return( v + ( v >= i ) );    // any of the group but i
   }

  // true if the search is stopped (by an exception of another worker) or
  // a limit is reached, which ends it
  bool stop( void ) {
   if( f_sh.frontier.stopped() )
    return( true );
   if( ! detail::bb_limit( f_a.f_options , f_sh.evaluated.load() , f_clock ,
                           f_sh.limit , f_sh.time ) )
    return( false );
   f_sh.frontier.stop();
   return( true );
   }

  const StealingBranchAndBound & f_a;           // the search
  Shared & f_sh;                                // the shared data
  unsigned f_id;                                // the index of the worker
  const Stopwatch & f_clock;                    // the clock of the search
  bool f_fifo;                                  // first in, first out
  bool f_deep;                                  // the deeper first on ties
  std::uint64_t f_seq = 0;                      // the pushes so far
  std::optional< Item > f_dive;                 // the node of its dive
  BBTrailPtr f_dive_t;                          // ... its trail
  std::vector< Item > v_kids;                   // the children of a node
  BBStats f_st;                                 // its counters
  detail::BBFrontier< Node , Value > f_fr;      // its leaves
  bool f_track;                                 // with the trails
  BBTrailPtr f_cur;                             // that of its node
  BBTrailPtr f_last;                            // ... of its last one
  bool f_stole = false;                         // its slot lowered to steal
  Value f_own{};                                // the own bound of its node
  std::shared_ptr< Parent > f_up;               // ... its parent, if any
  std::size_t f_group;                          // the workers of its group
  std::uint64_t f_x;                            // its draws of victims
  std::size_t f_try = 0;                        // the attempts so far
  std::size_t f_first = 0;                      // the first of a round
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const P & f_p;                                       ///< the problem
 Options f_options;                           ///< the options
 Executor * f_ex = nullptr;                   ///< given, or nullptr
 ADS_NO_UNIQUE_ADDRESS ObserverSlot< Observer > f_obs;  ///< the observer

 };  // end( class( StealingBranchAndBound ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_StealingBranchAndBound */

/*--------------------------------------------------------------------------*/
/*------------------- End File StealingBranchAndBound.h --------------------*/
/*--------------------------------------------------------------------------*/
