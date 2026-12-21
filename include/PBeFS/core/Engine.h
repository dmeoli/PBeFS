/*--------------------------------------------------------------------------*/
/*----------------------------- File Engine.h ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for BestFirstEngine, the one step of best-first search that
 * the sequential A* and branch-and-bound run, and that the parallel schemes
 * run on each worker. Every difference between the two families is a
 * policy, chosen by the type Policies [see BestFirstEngine]: where the open
 * nodes live and which one is selected (Open), whether duplicates are
 * detected (Closed), what happens to a selected node (Eval: evaluated and
 * pruned lazily, as in a B&B, or closed and goal-tested eagerly, as in A*),
 * how a child gets its key and is pruned when generated (Children), what
 * prunes and what ends the search (Rule), the incumbent (Inc), what is kept
 * of the explored part (Keep) and where the limits are tested (Limits),
 * plus the nodes a caller hands over while the search runs (Feed), the
 * values shared with other workers (Shared) and the periodic report of the
 * bound (Report). The step is the following, the same for every search:
 *
 * \code{.unparsed}
 *  1  procedure STEP
 *  2     feed.absorb();  shared.read()
 *  3     open.drop_stale( inc )             ▷ graph entries of an old g
 *  4     if open is empty then
 *  5        if the feed may give more then wait, unless a limit; repeat
 *  6        else over
 *  7     b ← shared.best( open.best_key() );  report.offer( b )
 *        (only if the incumbent is known, or Shared or Report is active)
 *  8     if inc is known and not rule.live( b , inc.cut ) then
 *  9        open.drain( keep );  over
 * 10     if limits.before() then over
 * 11     h ← open.select();  if open.stale( h ) then repeat
 * 12     v ← eval.on_select( h )            ▷ prune, evaluate, goal test
 * 13     if v is solved then over;  if v is skipped then repeat (no
 *        limit tested, as for a stale entry);  if v is pruned then go to 15
 * 14     the children of h, through children.admit (Closed), the incumbent
 *        at their generation, their bound and the pruning, pushed now or
 *        after the expansion by open.push_order
 * 15     if limits.after() then over
 * \endcode
 *
 * The engine holds the policies and calls them in this order; the code
 * that knows a family is in its policies, written once and used by every
 * search that picks them, so that a feature of a policy (the locality of
 * the selection, the order of the ties, the observer events, the counters,
 * the limits) reaches all of them. The policies are template types with
 * inline members, and the engine adds no call that the hand-written loops
 * did not make: with the policies of AStar and of BranchAndBoundSearch it
 * evaluates and expands the same nodes in the same order.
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

#ifndef __PBeFS_Engine
 #define __PBeFS_Engine
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <concepts>

#include <optional>

#include <utility>

#include "PBeFS/core/Result.h"

#include "PBeFS/core/SearchModel.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// what Eval decides of a selected node
enum class Verdict {
 expand ,      ///< its children are generated
 pruned ,      ///< it is dropped (pruned, infeasible, a leaf)
 skip ,        ///< it is dropped before any expansion, the limits not
               ///< tested, as for a stale entry (pushed again by the lazy
               ///< A*, dominated, a goal recorded by an exhaustive search)
 solved        ///< the search is over (a goal selected by A*)
 };

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS BestFirstEngine -------------------------*/
/*--------------------------------------------------------------------------*/
/// the best-first search of the model M with the policies of Policies
/** M is the model of the search [see SearchModel.h], whose types the
 * policies use; Policies is a type with the member types Open, Closed,
 * Eval, Children, Rule, Inc, Keep, Limits, Feed, Shared and Report, each
 * the type of a policy, and Stats, the type of the counters; the engine
 * owns one object of each policy, built in place from the configuration of
 * the search that runs it, and its step() calls them in the order of the
 * file header. A policy reads the others through the engine, which it
 * receives as the first argument of its members, so that the policies need
 * not know each other's types beyond the members they call. */

template< SearchModel M , class Policies >
class BestFirstEngine {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using Model = M;                                ///< the model
 using Open = typename Policies::Open;           ///< the open nodes
 using Closed = typename Policies::Closed;       ///< the duplicates
 using Eval = typename Policies::Eval;           ///< the selected node
 using Children = typename Policies::Children;   ///< the children
 using Rule = typename Policies::Rule;           ///< pruning and ending
 using Inc = typename Policies::Inc;             ///< the incumbent
 using Keep = typename Policies::Keep;           ///< the explored part
 using Limits = typename Policies::Limits;       ///< the limits
 using Feed = typename Policies::Feed;           ///< the nodes handed over
 using Shared = typename Policies::Shared;       ///< the shared values
 using Report = typename Policies::Report;       ///< the report of bounds
 using Stats = typename Policies::Stats;         ///< the counters

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, building each policy in place from the configuration c
 /// (the problem or Domain, the options, the observer, the worker), so that
 /// a search is made from a set of parameters, and taking the counters,
 /// which must outlive the engine

 template< class Config >
 BestFirstEngine( const Config & c , Stats & st )
  : open( c ) , closed( c ) , eval( c ) , children( c ) , rule( c ) ,
    inc( c ) , keep( c ) , limits( c ) , feed( c ) , shared( c ) ,
    report( c ) , st( st ) {}

 BestFirstEngine( const BestFirstEngine & ) = delete;
 BestFirstEngine & operator=( const BestFirstEngine & ) = delete;

/*-------------------------------- SOLVING ---------------------------------*/
 /// one step [see the file header]: nothing while the search goes on,
 /// otherwise how it ended, Outcome::optimal standing for "over" (the
 /// search then tells, by its incumbent, whether it found a solution)

 [[nodiscard]] std::optional< Outcome > step( void ) {
  Outcome o;
  if( advance( o ) )
   return( std::nullopt );
  return( o );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the steps until the search is over, returning how it ended; if the
 /// model asks for it [see flattens_search_v], every call made by the step
 /// is inlined into this loop (flatten), so that the choice of what to
 /// inline, which would otherwise differ from one family, compiler and
 /// OPEN list to the other, never puts a call of the queue or of the table
 /// out of line; otherwise the compiler chooses

 [[nodiscard]] Outcome run( void ) {
  if constexpr( flat )
   return( run_flat() );
  else
   return( run_steps() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the steps from the given nodes, each given to open.seed() (the root,
 /// or the leaves kept by a previous search), returning how it ended

 template< class Seeds >
 [[nodiscard]] Outcome run( Seeds && seeds ) {
  for( auto & s : seeds )
   open.seed( *this , std::move( s ) );
  return( run() );
  }

/*--------------------------------- DATA -----------------------------------*/
 // public, so that each policy reads the others through the engine

 Open open;                ///< the open nodes
 Closed closed;            ///< the duplicates, if any
 Eval eval;                ///< what happens to a selected node
 Children children;        ///< what happens to its children
 Rule rule;                ///< what prunes and what ends
 Inc inc;                  ///< the incumbent
 Keep keep;                ///< what is kept of the explored part
 Limits limits;            ///< the limits
 Feed feed;                ///< the nodes handed over while running
 Shared shared;            ///< the values shared with other workers
 Report report;            ///< the periodic report of the bound
 Stats & st;               ///< the counters

/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
 /// true if run() inlines every call of the step: the flatten of the
 /// model, flattens_search_v of the model if it has none

 static constexpr bool flat = [] {
  if constexpr( requires { { M::flatten } -> std::convertible_to< bool >; } )
   return( bool( M::flatten ) );
  else
   return( flattens_search_v< M > );
  }();

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the loop of run(), with every call of the step inlined

 [[nodiscard , gnu::flatten]] Outcome run_flat( void ) {
  Outcome o;
  while( advance( o ) ) {}
  return( o );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the loop of run(), with the choices of the compiler

 [[nodiscard]] Outcome run_steps( void ) {
  Outcome o;
  while( advance( o ) ) {}
  return( o );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// one step, true while the search goes on, otherwise false with how it
 /// ended in o; step() and run() are made of it, so that the loop of run()
 /// tests a flag rather than an optional

 bool advance( Outcome & o ) {
  feed.absorb( *this );
  shared.read( *this );
  open.drop_stale( *this );
  if( open.empty() ) {
   if( ! feed.more() )
    return( end( o , Outcome::optimal ) );
   if( const auto w = limits.waiting( *this ) )
    return( end( o , *w ) );
   feed.wait();
   return( true );
   }
  // the best key, read only when the incumbent, the shared values or the
  // report use it, so that a search pays for it only then
  const bool known = inc.known();
  if( Shared::active || Report::active || known ) {
   const auto b = shared.best( *this , open.best_key( *this ) );
   report.offer( *this , b );
   if( known && ! rule.live( b , inc.cut() ) ) {
    open.drain( *this );
    return( end( o , Outcome::optimal ) );
    }
   }
  if( const auto l = limits.before( *this ) )
   return( end( o , *l ) );
  auto h = open.select( *this );
  if( open.stale( h ) )
   return( true );
  const Verdict v = eval.on_select( *this , h );
  if( v == Verdict::skip )
   return( true );
  if( v == Verdict::solved )
   return( end( o , Outcome::optimal ) );
  if( v == Verdict::expand ) {
   children.expand( *this , h );
   open.after_expansion( *this , h );
   }
  if( const auto l = limits.after( *this ) )
   return( end( o , *l ) );
  return( true );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the end of a search with how it ended

 static bool end( Outcome & o , Outcome e ) noexcept {
  o = e;
  return( false );
  }

/*--------------------------------------------------------------------------*/

 };  // end( class( BestFirstEngine ) )

/*--------------------------------------------------------------------------*/
/*------------------------ THE POLICIES THAT DO NOTHING --------------------*/
/*--------------------------------------------------------------------------*/
/// no nodes handed over while the search runs

struct NoFeed {
 template< class C > explicit NoFeed( const C & ) noexcept {}
 template< class E > void absorb( E & ) const noexcept {}
 [[nodiscard]] static constexpr bool more( void ) noexcept { return( false ); }
 void wait( void ) const noexcept {}
 };

/// no values shared with other workers: the best key is that of OPEN

struct NoShared {
 static constexpr bool active = false;   ///< the best key is not read
 template< class C > explicit NoShared( const C & ) noexcept {}
 template< class E > void read( E & ) const noexcept {}
 template< class E , class V >
 [[nodiscard]] static constexpr V best( E & , V b ) noexcept { return( b ); }
 };

/// no periodic report of the bound

struct NoReport {
 static constexpr bool active = false;   ///< the best key is not read
 template< class C > explicit NoReport( const C & ) noexcept {}
 template< class E , class V > void offer( E & , const V & ) const noexcept {}
 };

/// no duplicate detection: the nodes are reached by one path, as in a tree

struct NoClosed {
 template< class C > explicit NoClosed( const C & ) noexcept {}
 };

/// nothing kept of the explored part

struct NoKeep {
 template< class C > explicit NoKeep( const C & ) noexcept {}
 };

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Engine */

/*--------------------------------------------------------------------------*/
/*---------------------------- End File Engine.h ---------------------------*/
/*--------------------------------------------------------------------------*/
