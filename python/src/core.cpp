/*--------------------------------------------------------------------------*/
/*----------------------------- File core.cpp ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The Python module pbefs._core, by nanobind: it runs A* (weighted, or
 * Dijkstra's algorithm with the heuristic zero), IDA*, the greedy search
 * and HDA* of PBeFS on the sliding-tile puzzles (with the pattern
 * databases of the 15-puzzle) and on the grid, with a TraceRecorder, and
 * returns the result of the search with its events as NumPy arrays, one
 * per field of TraceRecord. A Domain is built by with_tiles() or
 * with_grid(), and run() instantiates each search once per Domain.
 *
 * A GraphReplanner keeps an incremental search on a DynamicGraph between
 * its solves: LPA* and D* Lite and, where threads can be started, HD-LPA*
 * and HD-D* Lite, or A* from scratch at every solve, to compare with them.
 * The graph is given by its arcs, whose costs set_cost() changes and whose
 * nodes set_blocked() blocks and frees, or by the cells of a grid with 4
 * or 8 moves, whose costs set_cell() changes (DynamicGraph::grid()), with
 * integer costs (GraphReplanner) but on a grid with 8 moves (real costs,
 * GraphReplannerReal); the robot of D* Lite (the start of A*) is moved by
 * move_to(), and each solve returns the events of that solve, the
 * right-hand sides set by the repairs included.
 *
 * run_knapsack() runs the Branch-and-Bound of the library, by the scheme
 * named in RunOptions::algo and the selection of RunOptions::selection, on
 * a 0-1 knapsack with integer profits and weights, and a KnapsackReplanner
 * keeps its IncrementalBranchAndBound between the changes of the capacity
 * and of the profits, each solve returning also the counters of the repair
 * and the leaves of the kept tree; the id of a node in the trace is its
 * index in the binary tree of the decisions [see KnapsackId]. Where no
 * thread can be started, only the scheme sequential runs.
 *
 * HDA* runs its workers on threads (executor "threads") or in turns on the
 * calling thread (executor "interleaved", see InterleavedExecutor), which
 * is the same at every run and the only one where no thread can be
 * started, e.g., in WebAssembly. On the interleaved executor the events
 * are returned in the order in which the workers made them; on threads, in
 * the order of TraceRecorder::merged().
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Università di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cstdint>

#include <map>

#include <memory>

#include <optional>

#include <stdexcept>

#include <string>

#include <utility>

#include <vector>

#include <nanobind/nanobind.h>

#include <nanobind/ndarray.h>

#include <nanobind/stl/pair.h>

#include <nanobind/stl/string.h>

#include <nanobind/stl/vector.h>

#include "PBeFS/astar/AStar.h"

#include "PBeFS/astar/AutoDistribution.h"

#include "PBeFS/astar/Distribution.h"

#include "PBeFS/astar/DynamicGraph.h"

#include "PBeFS/astar/GreedySearch.h"

#include "PBeFS/astar/Grid.h"

#include "PBeFS/astar/HDAStar.h"

#include "PBeFS/astar/IDAStar.h"

#include "PBeFS/astar/LPAStar.h"

#include "PBeFS/astar/ParallelIDAStar.h"

#include "PBeFS/astar/PatternDatabase.h"

#include "PBeFS/astar/PermutationPDB.h"

#include "PBeFS/astar/RubiksCube.h"

#include "PBeFS/astar/SlidingTile.h"

#include "PBeFS/astar/SortedDDDAStar.h"

#include "PBeFS/astar/TowersOfHanoi.h"

#include "PBeFS/bnb/BranchAndBoundScheme.h"

#include "PBeFS/bnb/IncrementalBranchAndBound.h"

#include "PBeFS/bnb/Knapsack.h"

#include "PBeFS/core/TraceRecorder.h"

#ifndef __EMSCRIPTEN__
 #include "PBeFS/astar/HDLPAStar.h"
#endif

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

namespace nb = nanobind;

using namespace PBeFS_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
// a sliding-tile puzzle with h1, the number of the tiles out of their goal
// cell (the same as in tools/TraceSearch.cpp)

template< class P >
class MisplacedTiles {

 public:

 using state_type = typename P::state_type;
 using cost_type = int;

 explicit MisplacedTiles( const typename P::board_type & start )
  : f_base( start ) , f_goal( P::pack( P::korf_goal() ) ) {}

 state_type initial_state( void ) const { return( f_base.initial_state() ); }

 bool is_goal( state_type s ) const { return( f_base.is_goal( s ) ); }

 std::uint64_t hash( state_type s ) const { return( f_base.hash( s ) ); }

 int heuristic( state_type s ) const {
  int h = 0;
  for( int c = 0 ; c < P::cells ; ++c )
   if( const int t = P::tile( s , c ) ; t && ( t != P::tile( f_goal , c ) ) )
    ++h;
  return( h );
  }

 template< class F >
 void for_each_successor( state_type s , int , F && f ) const {
  f_base.for_each_successor( s , 0 , [ & ]( state_type t , int c , int ) {
   f( t , c , heuristic( t ) );
   } );
  }

 private:

 P f_base;                                       // the puzzle
 state_type f_goal;                              // the goal, packed

 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the Domain D with the heuristic 0, on which A* is Dijkstra's algorithm

template< class D >
class Zero {

 public:

 using state_type = state_t< D >;
 using cost_type = cost_t< D >;

 explicit Zero( const D & d ) : f_d( d ) {}

 state_type initial_state( void ) const { return( f_d.initial_state() ); }

 bool is_goal( const state_type & s ) const { return( f_d.is_goal( s ) ); }

 std::uint64_t hash( const state_type & s ) const { return( f_d.hash( s ) ); }

 cost_type heuristic( const state_type & ) const { return( 0 ); }

 template< class F >
 void for_each_successor( const state_type & s , cost_type , F && f ) const {
  f_d.for_each_successor( s , f_d.heuristic( s ) ,
                          [ & ]( const state_type & t , cost_type c ,
                                 cost_type ) {
   f( t , c , cost_type( 0 ) );
   } );
  }

 private:

 const D & f_d;                                  // the Domain

 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the id of a state in the trace: the state itself, a word for the puzzles
// (4 bits per cell, cell 0 in the lowest bits) and the index y w + x of a
// cell of the grid

struct StateId {
 template< class S >
 std::uint64_t operator()( const S & s ) const {
  return( std::uint64_t( s ) );
  }
 };

using Recorder = TraceRecorder< StateId >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// an observer that forwards every hook to a Recorder and, the workers
// running on one thread, keeps the worker of each event recorded in the
// order of the calls

class OrderedRecorder {

 public:

 explicit OrderedRecorder( Recorder & r ) : f_r( r ) {}

 void on_start( unsigned p ) { f_r.on_start( p ); v_order.clear(); }

 void on_finish( void ) { f_r.on_finish(); }

#define PBEFS_FORWARD( hook )                                    \
 template< class... A >                                          \
 void hook( unsigned i , A &&... a ) {                           \
  const std::size_t n = f_r.events( i ).size();                  \
  f_r.hook( i , std::forward< A >( a )... );                     \
  if( f_r.events( i ).size() > n )                               \
   v_order.push_back( std::uint32_t( i ) );                      \
  }

 PBEFS_FORWARD( on_expand )
 PBEFS_FORWARD( on_generate )
 PBEFS_FORWARD( on_duplicate )
 PBEFS_FORWARD( on_open_push )
 PBEFS_FORWARD( on_open_pop )
 PBEFS_FORWARD( on_message )
 PBEFS_FORWARD( on_threshold )
 PBEFS_FORWARD( on_solution )
 PBEFS_FORWARD( on_update )

#undef PBEFS_FORWARD

 // the events recorded, in the order of the calls
 std::vector< TraceRecord > ordered( void ) const {
  std::vector< std::size_t > next( f_r.workers() , 0 );
  std::vector< TraceRecord > all;
  all.reserve( v_order.size() );
  for( const std::uint32_t i : v_order )
   all.push_back( f_r.events( i )[ next[ i ]++ ] );
  return( all );
  }

 private:

 Recorder & f_r;
 std::vector< std::uint32_t > v_order;

 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the options of a run, from Python

struct RunOptions {
 std::string algo = "astar";            // astar, idastar, greedy or hda,
                                        // or the scheme of B&B
 unsigned threads = 1;                  // the workers of HDA*
 std::string dist = "Z";                // Z, A, H, P, or a distribution
                                        // built on a sample (e.g. CZ,
                                        // GF(2)) [see with_distribution()]
 std::string executor = "interleaved";  // interleaved or threads
 unsigned slice = 1;                    // turns of a worker in a row
 std::size_t batch = 1;                 // nodes in a message
 std::size_t cap = 1 << 20;             // events recorded, 0 none
 std::size_t limit = 0;                 // nodes stored, 0 none
 double weight = 1;                     // the weight of A*
 std::uint32_t mask = trace_all;        // the kinds of events recorded
 int block = 4;                         // the blocks of the grid (AZH)
 std::string selection = "best_first";  // the order of the nodes of B&B
 double locality = 0;                   // the window of the selection by
                                        // locality of B&B, 0 none
 std::string layout = "compact";        // the nodes and the places of
                                        // CLOSED of A*: compact or wide
                                        // [see NodeLayout]
 bool dive = true;                      // the bucket of largest g first in
                                        // the sorted DDD-A* (false: least)
 std::size_t sample = 32768;            // expansions of the sample of a
                                        // distribution built on a sample
 std::uint64_t seed = 1;                // the seed of its table
 };

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
// a vector as a NumPy array that owns it

template< class T >
static nb::ndarray< nb::numpy , T , nb::ndim< 1 > > to_numpy(
 std::vector< T > && v )
{
 auto * p = new std::vector< T >( std::move( v ) );
 nb::capsule owner( p , []( void * q ) noexcept {
  delete static_cast< std::vector< T > * >( q );
  } );
 return( nb::ndarray< nb::numpy , T , nb::ndim< 1 > >( p->data() ,
                                                      { p->size() } ,
                                                      owner ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the events as a dict of NumPy arrays, one per field

static nb::dict events_dict( const std::vector< TraceRecord > & ev )
{
 const std::size_t n = ev.size();
 std::vector< std::uint8_t > kind( n );
 std::vector< std::uint32_t > worker( n ) , other( n );
 std::vector< std::uint64_t > step( n ) , id( n ) , parent( n ) , size( n );
 std::vector< double > g( n ) , h( n ) , f( n );
 for( std::size_t k = 0 ; k < n ; ++k ) {
  const TraceRecord & r = ev[ k ];
  kind[ k ] = std::uint8_t( r.type );
  worker[ k ] = r.worker;
  other[ k ] = r.other;
  step[ k ] = r.step;
  id[ k ] = r.id;
  parent[ k ] = r.parent;
  size[ k ] = r.size;
  g[ k ] = r.g;
  h[ k ] = r.h;
  f[ k ] = r.f;
  }
 nb::dict d;
 d[ "kind" ] = to_numpy( std::move( kind ) );
 d[ "worker" ] = to_numpy( std::move( worker ) );
 d[ "step" ] = to_numpy( std::move( step ) );
 d[ "id" ] = to_numpy( std::move( id ) );
 d[ "parent" ] = to_numpy( std::move( parent ) );
 d[ "size" ] = to_numpy( std::move( size ) );
 d[ "g" ] = to_numpy( std::move( g ) );
 d[ "h" ] = to_numpy( std::move( h ) );
 d[ "f" ] = to_numpy( std::move( f ) );
 d[ "other" ] = to_numpy( std::move( other ) );
 return( d );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the result of a search as a dict

template< class D >
static nb::dict result_dict( const Solution< state_t< D > ,
                                             cost_t< D > > & sol ,
                             const Recorder & rec ,
                             std::vector< TraceRecord > && ev )
{
 nb::dict d;
 d[ "status" ] = sol.solved() ? "solved"
                 : sol.status == Status::unsolvable ? "unsolvable"
                 : sol.status == Status::bound_held ? "bound_held"
                 : sol.status == Status::bound_optimal ? "bound_optimal"
                 : "limit";
 d[ "cost" ] = double( sol.cost );
 std::vector< std::uint64_t > path;
 for( const auto & s : sol.path )
  path.push_back( std::uint64_t( s ) );
 d[ "path" ] = path;
 const SearchStats & st = sol.stats;
 nb::dict s;
 s[ "expanded" ] = st.expanded;
 s[ "reexpanded" ] = st.reexpanded;
 s[ "generated" ] = st.generated;
 s[ "duplicates" ] = st.duplicates;
 s[ "sent" ] = st.sent;
 s[ "messages" ] = st.messages;
 s[ "stored" ] = st.stored;
 s[ "bytes" ] = st.bytes;
 s[ "iterations" ] = st.iterations;
 s[ "under" ] = st.under;
 s[ "rescans" ] = st.rescans;
 s[ "delta" ] = st.delta;
 s[ "restarts" ] = st.restarts;
 s[ "relaxes" ] = st.relaxes;
 s[ "invalidates" ] = st.invalidates;
 s[ "seconds" ] = st.seconds;
 s[ "expanded_by" ] = st.expanded_by;
 s[ "co" ] = st.communication_overhead();
 s[ "lb" ] = st.load_balance();
 s[ "stored_by" ] = st.stored_by;
 d[ "stats" ] = s;
 d[ "workers" ] = rec.workers();
 d[ "dropped" ] = rec.dropped();
 d[ "events" ] = events_dict( ev );
 return( d );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the solution of the search s, the GIL released meanwhile

template< class S >
static auto solve( S & s )
{
 nb::gil_scoped_release unlocked;
 return( s.solve() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// f( z ) with z the distribution o.dist of d among p workers: Z, A, H and P
// by their classes, any other name (e.g. CZ, the GF(2) code of
// coded_kernel()) built by make_distribution() on a sample of o.sample
// expansions of d, which depends on its start and its goal

template< class D , class F >
static auto with_distribution( const D & d , const RunOptions & o ,
                               unsigned p , F && f )
{
 if( o.dist == "H" )
  return( f( StateHashDistribution< D >( d ) ) );
 if constexpr( FeatureDomain< D > ) {
  if( o.dist == "Z" )
   return( f( ZobristDistribution< D >( d ) ) );
  if constexpr( AbstractFeatureDomain< D > )
   if( o.dist == "A" )
    return( f( AbstractZobristDistribution< D >( d ) ) );
  if constexpr( PerfectHashDomain< D > )
   if( o.dist == "P" )
    return( f( PerfectHashDistribution< D >( d ) ) );
  if( ( o.dist != "A" ) && ( o.dist != "P" ) ) {
   const FeatureModel< D > m( d , o.sample );
   return( f( make_distribution( m , o.dist , 1 , o.seed , p ) ) );
   }
  }
 else
  if constexpr( PerfectHashDomain< D > )
   if( o.dist == "P" )
    return( f( PerfectHashDistribution< D >( d ) ) );
 throw( std::invalid_argument( "the distribution " + o.dist +
                               " does not apply to this domain" ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// HDA* of D with the distribution z on the executor of o

template< class D , class Dist >
static nb::dict run_hda( const D & d , const Dist & z , const RunOptions & o ,
                         const ParallelOptions & po )
{
 Recorder rec( StateId() , o.cap , o.mask );
 if( o.executor == "interleaved" ) {
  using R = OrderedRecorder;
  R obs( rec );
  InterleavedExecutor ex( po.threads , o.slice );
  HDAStar< D , Dist , InterleavedExecutor , search_open_t< D > ,
           ADS::ChannelsOf< InterleavedExecutor > , ClosedSlots::index , R > s(
   d , z , po );
  s.set_executor( ex );
  s.set_observer( obs );
  const auto sol = solve( s );
  return( result_dict< D >( sol , rec , obs.ordered() ) );
  }
 #ifndef __EMSCRIPTEN__
  if( o.executor == "threads" ) {
   HDAStar< D , Dist , ADS::ThreadPool , search_open_t< D > ,
            ADS::ChannelsOf< ADS::ThreadPool > , ClosedSlots::index ,
            Recorder > s( d , z , po );
   s.set_observer( rec );
   const auto sol = solve( s );
   return( result_dict< D >( sol , rec , rec.merged() ) );
   }
 #endif
 throw( std::invalid_argument( "unknown or unavailable executor " +
                               o.executor ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the options of the searches of PBeFS from those of a run

static ParallelOptions parallel_options( const RunOptions & o )
{
 ParallelOptions po;
 po.threads = o.threads;
 po.batch = o.batch;
 po.flush_period = 1;
 po.node_limit = o.limit;
 po.weight = o.weight;
 return( po );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// A* (weighted by o.weight) on the Domain d

template< class D , class Open , ClosedSlots S >
static nb::dict run_astar_with( const D & d , const RunOptions & o )
{
 Recorder rec( StateId() , o.cap , o.mask );
 OrderedRecorder obs( rec );
 AStar< D , Open , S , OrderedRecorder > s( d , parallel_options( o ) );
 s.set_observer( obs );
 const auto sol = solve( s );
 return( result_dict< D >( sol , rec , obs.ordered() ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// A* (weighted by o.weight) on the Domain d, with the nodes and the places
// of CLOSED of o.layout

template< class D >
static nb::dict run_astar( const D & d , const RunOptions & o )
{
 if( o.layout == "compact" )
  return( run_astar_with< D , search_open_t< D > , ClosedSlots::index >( d ,
                                                                        o ) );
 if( o.layout == "wide" )
  return( run_astar_with< D , default_open_t< D > , ClosedSlots::wide >( d ,
                                                                        o ) );
 throw( std::invalid_argument( "unknown layout " + o.layout ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the sorted DDD-A* on the Domain d, with the bucket of o.dive, on o.threads
// workers, its report (the expansions of each layer f, the bytes of CLOSED
// and of OPEN) in "report"; it records no event

template< class D >
static nb::dict run_sorted_ddd( const D & d , const RunOptions & o )
{
 #ifdef __EMSCRIPTEN__
  if( o.threads > 1 )
   throw( std::invalid_argument( "the sorted DDD-A* on one worker only "
                                 "without threads" ) );
 #endif
 SortedDDDOptions so;
 so.dive = o.dive;
 SearchOptions opt;
 opt.node_limit = o.limit;
 SortedDDDReport r;
 const SortedDDDAStar< D > s( d , o.threads , opt , so );
 const auto sol = [ & ] {
  nb::gil_scoped_release unlocked;
  return( s.solve( r ) );
  }();
 Recorder rec( StateId() , 0 , 0 );
 nb::dict out = result_dict< D >( sol , rec , {} );
 nb::dict rep;
 rep[ "layers" ] = r.layers;
 rep[ "closed_bytes" ] = r.closed_bytes;
 rep[ "peak_open_bytes" ] = r.peak_open_bytes;
 rep[ "peak_bytes" ] = r.peak_bytes;
 rep[ "runs" ] = r.runs;
 rep[ "merges" ] = r.merges;
 out[ "report" ] = rep;
 return( out );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the search o.algo on the Domain d

template< class D >
static nb::dict run( const D & d , const RunOptions & o )
{
 const ParallelOptions po = parallel_options( o );
 if( o.algo == "astar" )
  return( run_astar( d , o ) );
 if( o.algo == "idastar" ) {
  Recorder rec( StateId() , o.cap , o.mask );
  OrderedRecorder obs( rec );
  IDAStar< D , OrderedRecorder > s( d , po );
  s.set_observer( obs );
  const auto sol = solve( s );
  return( result_dict< D >( sol , rec , obs.ordered() ) );
  }
 if( o.algo == "greedy" ) {
  Recorder rec( StateId() , o.cap , o.mask );
  OrderedRecorder obs( rec );
  GreedyOptions go;
  go.node_limit = o.limit;
  GreedySearch< D , OrderedRecorder > s( d , go );
  s.set_observer( obs );
  const auto sol = solve( s );
  return( result_dict< D >( sol , rec , obs.ordered() ) );
  }
 if( o.algo == "hda" )
  return( with_distribution( d , o , po.threads , [ & ]( const auto & z ) {
   return( run_hda( d , z , o , po ) );
   } ) );
 if( o.algo == "sddd" ) {
  if constexpr( SortedDDDDomain< D > )
   return( run_sorted_ddd( d , o ) );
  throw( std::invalid_argument( "the sorted DDD-A* does not apply to this "
                                "domain" ) );
  }
 throw( std::invalid_argument( "unknown algorithm " + o.algo ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the additive pattern database of the partition named (555 or 663) of
// the 15-puzzle, built once on the calling thread and kept

static const AdditivePDB< 4 , 4 > & pdb15( const std::string & name )
{
 static std::map< std::string , std::unique_ptr< AdditivePDB< 4 , 4 > > >
  built;
 auto & p = built[ name ];
 if( ! p ) {
  PDBOptions po;
  po.threads = 1;
  nb::gil_scoped_release unlocked;
  p = std::make_unique< AdditivePDB< 4 , 4 > >(
   AdditivePDB< 4 , 4 >::make< InterleavedExecutor >(
    name == "555" ? partition_15_5_5_5() : partition_15_6_6_3() ,
    FifteenPuzzle::korf_goal() , po ) );
  }
 return( *p );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// calls f on the sliding-tile puzzle P of the tiles with the heuristic h:
// h1, h2 (Manhattan), zero, and for the 15-puzzle 555 and 663

template< class P , class F >
static auto with_tiles( const std::vector< int > & tiles ,
                        const std::string & h , F && f )
{
 typename P::board_type b{};
 if( tiles.size() != b.size() )
  throw( std::invalid_argument( "the board has " + std::to_string(
                                b.size() ) + " cells" ) );
 for( std::size_t c = 0 ; c < b.size() ; ++c )
  b[ c ] = std::uint8_t( tiles[ c ] );
 if( h == "h1" )
  return( f( MisplacedTiles< P >( b ) ) );
 if( h == "h2" )
  return( f( P( b ) ) );
 if( h == "zero" ) {
  const P d( b );
  return( f( Zero< P >( d ) ) );
  }
 if constexpr( P::cells == 16 )
  if( ( h == "555" ) || ( h == "663" ) )
   return( f( SlidingTilePDB< 4 , 4 >( b , pdb15( h ) ) ) );
 throw( std::invalid_argument( "unknown heuristic " + h ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the search of o on the puzzle P of the tiles with the heuristic h

template< class P >
static nb::dict run_tiles( const std::vector< int > & tiles ,
                           const std::string & h , const RunOptions & o )
{
 return( with_tiles< P >( tiles , h , [ & ]( const auto & d ) {
  return( run( d , o ) );
  } ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the heuristic h of each board of the puzzle P

template< class P >
static std::vector< double > heuristics(
 const std::vector< std::vector< int > > & boards , const std::string & h )
{
 std::vector< double > out;
 for( const auto & b : boards )
  out.push_back( with_tiles< P >( b , h , []( const auto & d ) {
   return( double( d.heuristic( d.initial_state() ) ) );
   } ) );
 return( out );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the heuristic of the Towers of Hanoi that is the largest of the additive
// pattern databases of some partitions of the disks [see HanoiPDB], each
// partition the sizes of its ranges from the smallest disk

class HanoiMaxPDB {

 public:

 HanoiMaxPDB( const std::vector< std::vector< unsigned > > & parts ,
              std::uint64_t goal ) {
  for( const auto & ks : parts )
   v_pdb.emplace_back( ks , goal , 1 );
  }

 unsigned operator()( std::uint64_t s ) const {
  unsigned h = 0;
  for( const auto & p : v_pdb )
   h = std::max( h , p( s ) );
  return( h );
  }

 private:

 std::vector< HanoiPDB > v_pdb;                  // one per partition

 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the HanoiMaxPDB of the partitions of the D disks for the goal, built on
// the calling thread at its first use and kept; throws if a partition does
// not sum to D

static const HanoiMaxPDB & hanoi_pdb(
 int D , const std::vector< std::vector< unsigned > > & parts ,
 std::uint64_t goal )
{
 std::string key = std::to_string( D ) + ":" + std::to_string( goal );
 for( const auto & ks : parts ) {
  unsigned n = 0;
  key += "|";
  for( unsigned k : ks ) {
   n += k;
   key += std::to_string( k ) + ",";
   }
  if( n != unsigned( D ) )
   throw( std::invalid_argument( "a partition of the disks sums to " +
                                 std::to_string( n ) + ", not to " +
                                 std::to_string( D ) ) );
  }
 static std::map< std::string , std::unique_ptr< HanoiMaxPDB > > built;
 auto & p = built[ key ];
 if( ! p ) {
  nb::gil_scoped_release unlocked;
  p = std::make_unique< HanoiMaxPDB >( parts , goal );
  }
 return( *p );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// calls f on the Towers of Hanoi of D disks from start to goal, with the
// heuristic 0 if parts is empty, else with the HanoiMaxPDB of parts

template< int D , class F >
static auto with_hanoi_of( std::uint64_t start , std::uint64_t goal ,
                           const std::vector< std::vector< unsigned > > &
                            parts , F && f )
{
 using H = TowersOfHanoi< D >;
 const H h( start , goal );
 if( parts.empty() )
  return( f( h ) );
 const PDBDomain< H , HanoiMaxPDB > e( h , hanoi_pdb( D , parts ,
                                                      goal & H::mask() ) );
 return( f( e ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// with_hanoi_of() for the disks 8, 10 or 12

template< class F >
static auto with_hanoi( int disks , std::uint64_t start , std::uint64_t goal ,
                        const std::vector< std::vector< unsigned > > & parts ,
                        F && f )
{
 switch( disks ) {
  case 8: return( with_hanoi_of< 8 >( start , goal , parts , f ) );
  case 10: return( with_hanoi_of< 10 >( start , goal , parts , f ) );
  case 12: return( with_hanoi_of< 12 >( start , goal , parts , f ) );
  default:
   throw( std::invalid_argument( "the Towers of Hanoi of 8, 10 or 12 "
                                 "disks" ) );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the search of o on the Towers of Hanoi of the disks, with the pattern
// databases of parts (none: the heuristic 0)

static nb::dict run_hanoi(
 int disks , std::uint64_t start , std::uint64_t goal ,
 const std::vector< std::vector< unsigned > > & parts , const RunOptions & o )
{
 return( with_hanoi( disks , start , goal , parts , [ & ]( const auto & d ) {
  return( run( d , o ) );
  } ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the heuristic of each of the states of the Towers of Hanoi of the disks

static std::vector< double > heuristics_hanoi(
 int disks , const std::vector< std::uint64_t > & states ,
 std::uint64_t goal , const std::vector< std::vector< unsigned > > & parts )
{
 return( with_hanoi( disks , goal , goal , parts , [ & ]( const auto & d ) {
  std::vector< double > out;
  for( std::uint64_t s : states )
   out.push_back( double( d.heuristic( s ) ) );
  return( out );
  } ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the map of the rows ('#' or '@' blocked, a digit its cost, any other
// character cost 1)

static GridMap grid_map( const std::vector< std::string > & rows )
{
 const int hgt = int( rows.size() );
 const int wid = hgt ? int( rows[ 0 ].size() ) : 0;
 GridMap m( wid , hgt );
 for( int y = 0 ; y < hgt ; ++y ) {
  if( int( rows[ y ].size() ) != wid )
   throw( std::invalid_argument( "the rows of the grid differ in length" ) );
  for( int x = 0 ; x < wid ; ++x ) {
   const char c = rows[ y ][ x ];
   m.set_cost( x , y , ( c == '#' ) || ( c == '@' ) ? 0
                       : ( c >= '1' ) && ( c <= '9' ) ? c - '0' : 1 );
   }
  }
 return( m );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// calls f on the grid of the map m from ( sx , sy ) to ( gx , gy ) with 4
// or 8 moves, blocks of side block (AZH), and the heuristic h (h, the
// distance with the moves, or zero)

template< class F >
static auto with_grid( const GridMap & m , int sx , int sy , int gx , int gy ,
                       int moves , const std::string & h , int block ,
                       F && f )
{
 const auto go = [ & ]( const auto & g ) {
  if( h == "h" )
   return( f( g ) );
  if( h == "zero" )
   return( f( Zero< std::remove_cvref_t< decltype( g ) > >( g ) ) );
  throw( std::invalid_argument( "the grid takes the heuristics h and "
                                "zero" ) );
  };
 if( moves == 4 )
  return( go( Grid< 4 >( m , sx , sy , gx , gy , block ) ) );
 if( moves == 8 )
  return( go( Grid< 8 >( m , sx , sy , gx , gy , block ) ) );
 throw( std::invalid_argument( "the grid has 4 or 8 moves" ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the search of o on a grid [see with_grid()]

static nb::dict run_grid( const std::vector< std::string > & rows , int sx ,
                          int sy , int gx , int gy , int moves ,
                          const std::string & h , const RunOptions & o )
{
 const GridMap m = grid_map( rows );
 return( with_grid( m , sx , sy , gx , gy , moves , h , o.block ,
                    [ & ]( const auto & d ) { return( run( d , o ) ); } ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the owner among o.threads workers of each cell of the grid of a search
// [see with_grid()] by the distribution o.dist [see with_distribution()],
// row by row, -1 for a blocked cell

static std::vector< int > grid_owners(
 const std::vector< std::string > & rows , int sx , int sy , int gx ,
 int gy , int moves , const std::string & h , const RunOptions & o )
{
 const GridMap m = grid_map( rows );
 const int w = m.width() , hh = m.height();
 const unsigned p = o.threads;
 return( with_grid( m , sx , sy , gx , gy , moves , h , o.block ,
                    [ & ]( const auto & g ) {
  using G = std::remove_cvref_t< decltype( g ) >;
  return( with_distribution( g , o , p , [ & ]( const auto & z ) {
   std::vector< int > out( std::size_t( w ) * hh , -1 );
   for( int y = 0 ; y < hh ; ++y )
    for( int x = 0 ; x < w ; ++x )
     if( m.cost( x , y ) )
      out[ std::size_t( y ) * w + x ] = int( z.owner(
       state_t< G >( std::size_t( y ) * w + x ) , p ) );
   return( out );
   } ) );
  } ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// a random map of PBeFS: the rows, '.' free and '#' blocked

static std::vector< std::string > random_grid( int w , int h , double p ,
                                               std::uint64_t seed )
{
 const GridMap m = GridMap::random( w , h , p , seed );
 std::vector< std::string > rows( h , std::string( w , '.' ) );
 for( int y = 0 ; y < h ; ++y )
  for( int x = 0 ; x < w ; ++x )
   if( ! m.cost( x , y ) )
    rows[ y ][ x ] = '#';
 return( rows );
 }

/*--------------------------------------------------------------------------*/
/*------------------------------ REPLANNING --------------------------------*/
/*--------------------------------------------------------------------------*/
// an incremental search on a DynamicGraph of costs Cost kept between its
// solve() [see the head of the file], the search o.algo being astar, lpa,
// dstarlite, hdlpa or hddstarlite (the last two with o.threads workers);
// the costs are integers but on a grid with 8 moves, where they are reals

template< class Cost >
class GraphReplanner {

 using G = DynamicGraph< Cost , ADS::Dynamic<> >;
 using S = state_t< G >;
 using LPA = LPAStar< G , LPAHeap , OrderedRecorder >;
 using DSL = DStarLite< G , LPAHeap , OrderedRecorder >;
 #ifndef __EMSCRIPTEN__
  using Dist = StateHashDistribution< G >;
  using HDLPA = HDLPAStar< G , Dist , ADS::ThreadPool , LPADefaultQueue ,
                           Recorder >;
  using HDDSL = HDDStarLite< G , Dist , ADS::ThreadPool , LPADefaultQueue ,
                             Recorder >;
 #endif

 public:

 // the graph of the nodes at the positions ( xs[ i ] , ys[ i ] ) and of the
 // arcs ( tails[ e ] , heads[ e ] ) of costs costs[ e ], from start to
 // goal, its heuristic the Manhattan distance times scale; each arc must
 // cost at least scale times the Manhattan distance of its ends, so that
 // the heuristic is consistent
 GraphReplanner( const std::vector< int > & xs ,
                 const std::vector< int > & ys ,
                 const std::vector< std::uint32_t > & tails ,
                 const std::vector< std::uint32_t > & heads ,
                 const std::vector< int > & costs , std::uint32_t start ,
                 std::uint32_t goal , int scale , const RunOptions & o )
  : f_g( xs.size() , start ) , f_o( o ) , f_goal( goal ) , f_robot( start ) ,
    f_rec( StateId() , o.cap , o.mask ) , f_obs( f_rec ) {
  const std::size_t n = xs.size();
  if( ( ys.size() != n ) || ( heads.size() != tails.size() ) ||
      ( costs.size() != tails.size() ) || ( goal >= n ) || ( scale < 0 ) )
   throw( std::invalid_argument( "GraphReplanner: bad graph" ) );
  for( std::size_t i = 0 ; i < n ; ++i )
   f_g.set_position( S( i ) , xs[ i ] , ys[ i ] );
  f_g.set_scale( scale );
  for( std::size_t e = 0 ; e < tails.size() ; ++e ) {
   if( ( tails[ e ] >= n ) || ( heads[ e ] >= n ) )
    throw( std::invalid_argument( "GraphReplanner: bad arc" ) );
   f_g.add_edge( tails[ e ] , heads[ e ] , 0 );
   check_cost( e , costs[ e ] );
   f_g.set_cost( e , costs[ e ] );
   }
  start_search( o );
  }

 // the grid of the rows ('.' or a digit free, '#' blocked) with 4 or 8
 // moves from ( sx , sy ) to ( gx , gy ) [see DynamicGraph::grid()], a
 // free cell not costing less than the least of the rows afterwards, for
 // which the heuristic was made
 GraphReplanner( const std::vector< std::string > & rows , int sx , int sy ,
                 int gx , int gy , int moves , const RunOptions & o )
  : f_map( grid_map( rows ) ) ,
    f_g( G::grid( *f_map , moves , cell( sx , sy ) ) ) , f_o( o ) ,
    f_goal( cell( gx , gy ) ) , f_robot( cell( sx , sy ) ) ,
    f_rec( StateId() , o.cap , o.mask ) , f_obs( f_rec ) {
  if( ! f_map->cost( sx , sy ) || ! f_map->cost( gx , gy ) )
   throw( std::invalid_argument( "GraphReplanner: the start or the goal "
                                 "is blocked or out of the grid" ) );
  f_min = f_map->min_cost();
  start_search( o );
  }

 // the shortest path with the graph as it is now, from the start (LPA*,
 // HD-LPA*) or from the robot (A*, D* Lite, HD-D* Lite)
 nb::dict solve( void ) {
  if( f_lpa ) {
   f_lpa->take_events( *f_log );
   const auto sol = ::solve( *f_lpa );
   return( result_dict< G >( sol , f_rec , f_obs.ordered() ) );
   }
  if( f_dsl ) {
   f_dsl->take_events( *f_log );
   const auto sol = ::solve( *f_dsl );
   return( result_dict< G >( sol , f_rec , f_obs.ordered() ) );
   }
  #ifndef __EMSCRIPTEN__
   if( f_hd ) {
    f_hd->take_events( *f_log );
    const auto sol = ::solve( *f_hd );
    return( result_dict< G >( sol , f_rec , f_rec.merged() ) );
    }
   if( f_hdd ) {
    f_hdd->take_events( *f_log );
    const auto sol = ::solve( *f_hdd );
    return( result_dict< G >( sol , f_rec , f_rec.merged() ) );
    }
  #endif
  RunOptions o = f_o;
  o.algo = "astar";
  return( run_astar( f_g , o ) );
  }

 // gives the arc e of a graph the cost c
 void set_cost( std::size_t e , int c ) {
  if( f_map )
   throw( std::invalid_argument( "set_cost: the cells of a grid change by "
                                 "set_cell" ) );
  if( e >= f_g.edges() )
   throw( std::invalid_argument( "set_cost: no such arc" ) );
  check_cost( e , c );
  f_g.set_cost( e , c );
  }

 // the cost of the arc e of a graph as it was set (also while an end is
 // blocked)
 int cost( std::size_t e ) const {
  if( f_map || ( e >= f_g.edges() ) )
   throw( std::invalid_argument( "cost: no such arc" ) );
  return( v_cost[ e ] );
  }

 // blocks the node s of a graph (b true) or frees it
 void set_blocked( std::uint32_t s , bool b ) {
  if( f_map )
   throw( std::invalid_argument( "set_blocked: the cells of a grid change "
                                 "by set_cell" ) );
  if( s >= f_g.size() )
   throw( std::invalid_argument( "set_blocked: no such node" ) );
  if( b && fixed( s ) )
   throw( std::invalid_argument( "set_blocked: the start, the goal or "
                                 "the robot cannot be blocked" ) );
  f_g.set_blocked( s , b );
  }

 // gives the cell ( x , y ) of a grid the cost c, 0 for blocked
 void set_cell( int x , int y , int c ) {
  if( ! f_map )
   throw( std::invalid_argument( "set_cell: not a grid" ) );
  if( ( x < 0 ) || ( y < 0 ) || ( x >= f_map->width() ) ||
      ( y >= f_map->height() ) || ( c < 0 ) || ( c > 9 ) )
   throw( std::invalid_argument( "set_cell: a cell or a cost out of range" ) );
  if( ( c == 0 ) && fixed( cell( x , y ) ) )
   throw( std::invalid_argument( "set_cell: the start, the goal or the "
                                 "robot cannot be blocked" ) );
  if( ( c != 0 ) && ( c < f_min ) )
   throw( std::invalid_argument( "set_cell: a cost below the least of the "
                                 "grid, for which the heuristic was made" ) );
  if( f_map->cost( x , y ) == c )
   return;
  f_map->set_cost( x , y , c );
  f_g.set_cell( *f_map , x , y );
  }

 // moves the robot to the node s
 void move_to( std::uint32_t s ) {
  if( f_lpa
      #ifndef __EMSCRIPTEN__
       || f_hd
      #endif
      )
   throw( std::invalid_argument( "move_to: LPA* and HD-LPA* keep their "
                                 "start" ) );
  if( ( s >= f_g.size() ) || f_g.blocked( s ) ||
      ( f_map && ! f_map->cost( int( s % unsigned( f_map->width() ) ) ,
                                int( s / unsigned( f_map->width() ) ) ) ) )
   throw( std::invalid_argument( "move_to: no such node, or blocked" ) );
  f_robot = s;
  if( f_dsl ) {
   f_dsl->move_to( S( s ) );
   return;
   }
  #ifndef __EMSCRIPTEN__
   if( f_hdd ) {
    f_hdd->move_to( S( s ) );
    return;
    }
  #endif
  f_g.set_start( S( s ) );                       // A* starts from the robot
  }

 // the number of arcs
 std::size_t edges( void ) const { return( f_g.edges() ); }

 private:

 // the node of the cell ( x , y ) of the rows, checked in the constructor
 S cell( int x , int y ) const {
  return( S( std::size_t( y ) * std::size_t( f_map->width() ) +
             std::size_t( x ) ) );
  }

 // whether s is the start, the goal or the robot, never blocked
 bool fixed( S s ) const {
  return( ( s == f_g.initial_state() ) || ( s == f_goal ) ||
          ( s == f_robot ) );
  }

 // makes the goal and the search o.algo
 void start_search( const RunOptions & o ) {
  f_g.set_goal( f_goal , true );
  if( o.algo != "astar" )
   f_log = std::make_unique< EventLog< G > >( f_g );
  SearchOptions so;
  so.node_limit = o.limit;
  if( o.algo == "lpa" ) {
   f_lpa = std::make_unique< LPA >( f_g , so );
   f_lpa->set_observer( f_obs );
   return;
   }
  if( o.algo == "dstarlite" ) {
   f_dsl = std::make_unique< DSL >( f_g , f_goal , f_robot , so );
   f_dsl->set_observer( f_obs );
   return;
   }
  #ifndef __EMSCRIPTEN__
   HDLPAOptions ho;
   ho.threads = o.threads;
   ho.batch = o.batch;
   ho.node_limit = o.limit;
   if( ( o.algo == "hdlpa" ) || ( o.algo == "hddstarlite" ) )
    f_dist = std::make_unique< Dist >( f_g );
   if( o.algo == "hdlpa" ) {
    f_hd = std::make_unique< HDLPA >( f_g , *f_dist , ho );
    f_hd->set_observer( f_rec );
    return;
    }
   if( o.algo == "hddstarlite" ) {
    f_hdd = std::make_unique< HDDSL >( f_g , *f_dist , f_goal , f_robot ,
                                       ho );
    f_hdd->set_observer( f_rec );
    return;
    }
  #endif
  if( o.algo != "astar" )
   throw( std::invalid_argument( "unknown or unavailable incremental "
                                 "search " + o.algo ) );
  }

 // throws if the arc e cannot cost c: below scale times the Manhattan
 // distance of its ends the heuristic would not be consistent
 void check_cost( std::size_t e , int c ) {
  if( c < f_g.pairwise_heuristic( f_g.tail( e ) , f_g.head( e ) ) )
   throw( std::invalid_argument( "set_cost: a cost below the scale times "
                                 "the distance of the ends of the arc" ) );
  if( v_cost.size() <= e )
   v_cost.resize( e + 1 );
  v_cost[ e ] = c;
  }

 std::optional< GridMap > f_map;                 // the cells of a grid
 G f_g;                                          // the graph, as now
 RunOptions f_o;                                 // the options
 S f_goal , f_robot;                             // the goal and the robot
 int f_min = 0;                                  // the least cell cost
 std::vector< int > v_cost;                      // the costs set
 std::unique_ptr< EventLog< G > > f_log;         // the changes to take
 Recorder f_rec;                                 // the events of a solve
 OrderedRecorder f_obs;                          // f_rec on one thread
 std::unique_ptr< LPA > f_lpa;
 std::unique_ptr< DSL > f_dsl;
 #ifndef __EMSCRIPTEN__
  std::unique_ptr< Dist > f_dist;
  std::unique_ptr< HDLPA > f_hd;
  std::unique_ptr< HDDSL > f_hdd;
 #endif

 };

/*--------------------------------------------------------------------------*/
// binds the GraphReplanner of costs Cost under the name

template< class Cost >
static void bind_replanner( nb::module_ & m , const char * name )
{
 using R = GraphReplanner< Cost >;
 nb::class_< R >( m , name )
  .def( nb::init< const std::vector< int > & , const std::vector< int > & ,
                  const std::vector< std::uint32_t > & ,
                  const std::vector< std::uint32_t > & ,
                  const std::vector< int > & , std::uint32_t , std::uint32_t ,
                  int , const RunOptions & >() ,
        nb::arg( "xs" ) , nb::arg( "ys" ) , nb::arg( "tails" ) ,
        nb::arg( "heads" ) , nb::arg( "costs" ) , nb::arg( "start" ) ,
        nb::arg( "goal" ) , nb::arg( "scale" ) , nb::arg( "options" ) )
  .def( nb::init< const std::vector< std::string > & , int , int , int , int ,
                  int , const RunOptions & >() ,
        nb::arg( "rows" ) , nb::arg( "sx" ) , nb::arg( "sy" ) ,
        nb::arg( "gx" ) , nb::arg( "gy" ) , nb::arg( "moves" ) ,
        nb::arg( "options" ) )
  .def( "solve" , &R::solve )
  .def( "set_cost" , &R::set_cost , nb::arg( "arc" ) , nb::arg( "cost" ) )
  .def( "cost" , &R::cost , nb::arg( "arc" ) )
  .def( "set_blocked" , &R::set_blocked , nb::arg( "node" ) ,
        nb::arg( "blocked" ) )
  .def( "set_cell" , &R::set_cell , nb::arg( "x" ) , nb::arg( "y" ) ,
        nb::arg( "cost" ) )
  .def( "move_to" , &R::move_to , nb::arg( "node" ) )
  .def( "edges" , &R::edges );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- THE KNAPSACK -------------------------------*/
/*--------------------------------------------------------------------------*/
// the 0-1 knapsack of the library with integer values, and the id of a
// node in the trace: its index in the binary tree of the decisions, 1 for
// the root and 2 i + x for the child of i that leaves out (x = 0) or takes
// (x = 1) the next item, so that the parent of i is i / 2

using Kp = BasicKnapsack< long >;

struct KnapsackId {
 std::uint64_t operator()( const Kp::node_type & n ) const {
  std::uint64_t id = 1;
  for( const char t : n.items( n.k ) )
   id = 2 * id + std::uint64_t( t );
  return( id );
  }
 };

using KpRecorder = TraceRecorder< KnapsackId >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the knapsack of the profits p, weights w (sorted by decreasing ratio of
// profit to weight) and capacity c; throws std::invalid_argument if they
// are not

static Kp knapsack( const std::vector< long > & p ,
                    const std::vector< long > & w , long c ,
                    bool explicit_children )
{
 if( ( p.size() != w.size() ) || p.empty() || ( p.size() > 60 ) ||
     ( c < 0 ) )
  throw( std::invalid_argument( "knapsack: from 1 to 60 items, a profit "
                                "and a weight each, and a capacity" ) );
 for( std::size_t i = 0 ; i < p.size() ; ++i ) {
  if( ( p[ i ] < 1 ) || ( w[ i ] < 1 ) )
   throw( std::invalid_argument( "knapsack: profits and weights above 0" ) );
  if( ( i > 0 ) && ( p[ i ] * w[ i - 1 ] > p[ i - 1 ] * w[ i ] ) )
   throw( std::invalid_argument( "knapsack: the items not sorted by "
                                 "decreasing ratio" ) );
  }
 Kp kp;
 kp.p = p;
 kp.w = w;
 kp.cap = c;
 kp.explicit_children = explicit_children;
 return( kp );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the options of the B&B from those of a run

static BasicParallelBBOptions< long > bb_options( const RunOptions & o )
{
 static const std::map< std::string , Selection > sel = {
  { "best_first" , Selection::best_first } ,
  { "depth_first" , Selection::depth_first } ,
  { "breadth_first" , Selection::breadth_first } ,
  { "best_estimate" , Selection::best_estimate } ,
  { "plunging" , Selection::plunging } };
 const auto it = sel.find( o.selection );
 if( it == sel.end() )
  throw( std::invalid_argument( "unknown selection " + o.selection ) );
 BasicParallelBBOptions< long > bo;
 bo.selection = it->second;
 bo.threads = o.threads;
 bo.node_limit = o.limit;
 bo.locality.count = true;
 if( o.locality > 0 ) {
  bo.locality.select = true;
  bo.locality.gap = o.locality;
  }
 return( bo );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the scheme o.algo, which only the sequential search is where no thread
// can be started

static BBScheme bb_scheme_of( const RunOptions & o )
{
 const BBScheme s = bb_scheme( o.algo );
 #ifdef __EMSCRIPTEN__
  if( s != BBScheme::sequential )
   throw( std::invalid_argument( "the scheme " + o.algo + " needs threads" ) );
 #endif
 return( s );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the result of a B&B of the knapsack kp as a dict, x the items of the
// incumbent [see BasicKnapsack::solution()]

static nb::dict bb_result_dict( const Kp & kp ,
                                const BBSolution< Kp::node_type , long > &
                                 sol , const KpRecorder & rec ,
                                std::vector< TraceRecord > && ev )
{
 static const char * const status[] = { "optimal" , "infeasible" ,
                                         "node_limit" , "time_limit" ,
                                         "aborted" };
 nb::dict d;
 d[ "status" ] = status[ std::size_t( sol.status ) ];
 d[ "value" ] = sol.feasible() ? double( sol.value ) : 0.0;
 d[ "bound" ] = double( sol.bound );
 std::vector< int > x;
 if( sol.node )
  for( const char t : kp.solution( *sol.node ) )
   x.push_back( int( t ) );
 d[ "x" ] = x;
 const BBStats & st = sol.stats;
 nb::dict s;
 s[ "evaluated" ] = st.evaluated;
 s[ "branched" ] = st.branched;
 s[ "generated" ] = st.generated;
 s[ "infeasible" ] = st.infeasible;
 s[ "pruned_generated" ] = st.pruned_generated;
 s[ "pruned_extracted" ] = st.pruned_extracted;
 s[ "pruned_evaluated" ] = st.pruned_evaluated;
 s[ "incumbents" ] = st.incumbents;
 s[ "sent" ] = st.sent;
 s[ "messages" ] = st.messages;
 s[ "moved" ] = st.moved;
 s[ "max_open" ] = st.max_open;
 s[ "seconds" ] = st.seconds;
 s[ "evaluated_by" ] = st.evaluated_by;
 d[ "stats" ] = s;
 d[ "workers" ] = rec.workers();
 d[ "dropped" ] = rec.dropped();
 d[ "events" ] = events_dict( ev );
 return( d );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the B&B of the scheme o.algo on the knapsack, with its events

static nb::dict run_knapsack( const std::vector< long > & p ,
                              const std::vector< long > & w , long c ,
                              bool explicit_children , const RunOptions & o )
{
 const Kp kp = knapsack( p , w , c , explicit_children );
 const BBScheme s = bb_scheme_of( o );
 const auto bo = bb_options( o );
 KpRecorder rec( KnapsackId() , o.cap , o.mask );
 BBSolution< Kp::node_type , long > sol;
 {
  nb::gil_scoped_release unlocked;
  sol = parallel_branch_and_bound< Kp , ADS::ThreadPool , KpRecorder >(
         kp , s , bo , std::nullopt , nullptr , & rec );
  }
 return( bb_result_dict( kp , sol , rec , rec.merged() ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS KnapsackReplanner -------------------------*/
/*--------------------------------------------------------------------------*/
// the IncrementalBranchAndBound of the library on a knapsack whose
// capacity and profits change between its solves, each of which returns
// its events and the counters of the repair; scratch() searches the data
// of now from the root with the same options, to compare with it

class KnapsackReplanner {

 public:

 using IB = IncrementalBranchAndBound< Kp , ADS::ThreadPool , KpRecorder >;

 KnapsackReplanner( const std::vector< long > & p ,
                    const std::vector< long > & w , long c ,
                    bool explicit_children , const RunOptions & o )
  : f_kp( knapsack( p , w , c , explicit_children ) ) , f_o( o ) ,
    f_rec( KnapsackId() , o.cap , o.mask ) ,
    f_ib( std::make_unique< IB >( f_kp , bb_options( o ) ,
                                  bb_scheme_of( o ) ) ) {
  f_ib->set_observer( f_rec );
  }

 // the first search from the root, and then the repair and the search of
 // the subtrees it reopens; the dict has also the counters of the repair
 // and the leaves of the kept tree (their ids and kinds)
 nb::dict solve( void ) {
  BBSolution< Kp::node_type , long > sol;
  {
   nb::gil_scoped_release unlocked;
   sol = f_ib->solve();
   }
  nb::dict d = bb_result_dict( f_kp , sol , f_rec , f_rec.merged() );
  const BBRepairStats & r = f_ib->repair_stats();
  nb::dict rs;
  rs[ "events" ] = r.events;
  rs[ "merged" ] = r.merged;
  rs[ "leaves" ] = r.leaves;
  rs[ "seeds" ] = r.seeds;
  rs[ "closed" ] = r.closed;
  rs[ "corrected" ] = r.corrected;
  rs[ "lost" ] = r.lost;
  rs[ "reopened" ] = r.reopened;
  rs[ "dropped" ] = r.dropped;
  rs[ "kept" ] = r.kept;
  rs[ "restarted" ] = r.restarted;
  d[ "repair" ] = rs;
  std::vector< std::uint64_t > ids;
  std::vector< int > kinds;
  for( const auto & l : f_ib->leaves() ) {
   ids.push_back( KnapsackId()( l.node ) );
   kinds.push_back( int( l.kind ) );
   }
  d[ "leaves" ] = ids;
  d[ "leaf_kinds" ] = kinds;
  return( d );
  }

 // the search of the data of now from the root, with the same options
 nb::dict scratch( void ) const {
  return( run_knapsack( f_kp.p , f_kp.w , f_kp.cap , f_kp.explicit_children ,
                        f_o ) );
  }

 // sets the capacity to c (a larger one needs explicit_children)
 void set_capacity( long c ) {
  if( c < 0 )
   throw( std::invalid_argument( "set_capacity: a negative capacity" ) );
  for( auto & e : f_kp.set_capacity( c ) )
   f_ib->on( std::move( e ) );
  }

 // sets the profit of the item j to pj, in profit_range( j )
 void set_profit( std::size_t j , long pj ) {
  if( j >= f_kp.p.size() )
   throw( std::invalid_argument( "set_profit: no such item" ) );
  for( auto & e : f_kp.set_profit( j , pj ) )
   f_ib->on( std::move( e ) );
  }

 // the profits that the item j may take, the items staying sorted
 std::pair< long , long > profit_range( std::size_t j ) const {
  if( j >= f_kp.p.size() )
   throw( std::invalid_argument( "profit_range: no such item" ) );
  return( f_kp.profit_range( j ) );
  }

 std::vector< long > profits( void ) const { return( f_kp.p ); }

 std::vector< long > weights( void ) const { return( f_kp.w ); }

 long capacity( void ) const { return( f_kp.cap ); }

 // the optimal value of the data of now, by the dynamic program
 long optimum( void ) const { return( f_kp.optimum() ); }

 private:

 Kp f_kp;                                        // the data, as now
 RunOptions f_o;                                 // the options
 KpRecorder f_rec;                               // the events of a solve
 std::unique_ptr< IB > f_ib;                     // the incremental search

 };

/*--------------------------------------------------------------------------*/
/*--------------------------------- MODULE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*------------------------------ RUBIK'S CUBE ------------------------------*/
/*--------------------------------------------------------------------------*/
// the cube of the 20 values of a state of RubiksCube

static RubiksCube::state_type cube_state( const std::vector< int > & v )
{
 RubiksCube::state_type s{};
 if( v.size() != s.size() )
  throw( std::invalid_argument( "a cube has 20 values" ) );
 for( std::size_t i = 0 ; i < s.size() ; ++i )
  s[ i ] = std::uint8_t( v[ i ] );
 return( s );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

static std::vector< int > cube_values( const RubiksCube::state_type & s )
{
 return( std::vector< int >( s.begin() , s.end() ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the cube after the moves (operators 3 f + t) from the cube v

static std::vector< int > rubik_apply( const std::vector< int > & v ,
                                       const std::vector< int > & moves )
{
 auto s = cube_state( v );
 for( int m : moves ) {
  if( ( m < 0 ) || ( m >= RubiksCube::moves ) )
   throw( std::invalid_argument( "a move is 0 to 17" ) );
  s = RubiksCube::apply( s , m );
  }
 return( cube_values( s ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

static std::vector< int > rubik_parse( const std::string & text )
{
 const auto v = RubiksCube::parse_moves( text );
 return( std::vector< int >( v.begin() , v.end() ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

static std::vector< int > rubik_walk( int n , std::uint64_t seed )
{
 return( cube_values( RubiksCube::random_walk( n , seed ) ) );
 }

#ifndef __EMSCRIPTEN__

using RubikTable = PermutationPDB< LexRanking , 4 >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the tables of the cube in 4 bits, the 8 corners and the first set of k
// edges and, if second, the second [see RubiksCube::edge_sets()], each
// built once on threads workers (or read from the directory cache) and
// kept

static std::vector< const RubikTable * > rubik_tables( unsigned edges ,
                                                       unsigned threads ,
                                                       const std::string &
                                                       cache , bool second )
{
 static std::unique_ptr< RubikTable > corners;
 static std::map< unsigned , std::pair< std::unique_ptr< RubikTable > ,
                                        std::unique_ptr< RubikTable > > >
  sets;
 const RubiksCube c;
 const auto [ a , b ] = RubiksCube::edge_sets( edges );
 auto & e = sets[ edges ];
 {
  nb::gil_scoped_release unlocked;
  if( ! corners )
   corners = std::make_unique< RubikTable >(
    c , 0 , std::vector< std::uint8_t >{ 0 , 1 , 2 , 3 , 4 , 5 , 6 , 7 } ,
    threads , cache );
  if( ! e.first )
   e.first = std::make_unique< RubikTable >( c , 1 , a , threads , cache );
  if( second && ! e.second )
   e.second = std::make_unique< RubikTable >( c , 1 , b , threads , cache );
  }
 std::vector< const RubikTable * > v{ corners.get() , e.first.get() };
 if( second )
  v.push_back( e.second.get() );
 return( v );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// f( e , h ) with h the heuristic of the tables src, the corners alone
// (corners) or with the edges (korf), stored as enc (nibble, byte, mod3,
// min2 or min4), and e the Domain of the cube d with it; without the
// table of the second set of edges, the first is looked up at the
// conjugate by the half turn about the axis of L and R, which gives the
// same values [see BasicRubikPDBHeuristic]

template< class F >
static auto with_rubik( const RubiksCube & d ,
                        const std::vector< const RubikTable * > & src ,
                        const std::string & heur , const std::string & enc ,
                        F && f )
{
 if( ( heur != "corners" ) && ( heur != "korf" ) )
  throw( std::invalid_argument( "the heuristics of the cube are corners and "
                                "korf" ) );
 const auto as = [ & ]< class T >( void ) {
  using H = PermutationHeuristic< RubiksCube , LexRanking , 4 , T >;
  std::vector< typename H::PDB > t;
  for( std::size_t j = 0 ; j < ( heur == "korf" ? src.size() : 1 ) ; ++j )
   t.emplace_back( *src[ j ] );
  std::vector< PermutationLookup > l;
  if( t.size() == 2 )
   l = { PermutationLookup{ 0 , {} } , PermutationLookup{ 1 , {} } ,
         PermutationLookup{ 1 , RubiksCube::symmetries()[ 1 ] } };
  const H h( d , std::move( t ) , std::move( l ) );
  if constexpr( T::relative )
   return( f( RelativePDBDomain< RubiksCube , H , 6 >( d , h ) , h ) );
  else
   return( f( PDBDomain< RubiksCube , H >( d , h ) , h ) );
  };
 if( enc == "nibble" )
  return( as.template operator()< AbstractionTable< 4 > >() );
 if( enc == "byte" )
  return( as.template operator()< AbstractionTable< 8 > >() );
 if( enc == "mod3" )
  return( as.template operator()< Mod3Table >() );
 if( enc == "min2" )
  return( as.template operator()< AbstractionTable< 4 , 2 > >() );
 if( enc == "min4" )
  return( as.template operator()< AbstractionTable< 4 , 4 > >() );
 throw( std::invalid_argument( "the encodings are nibble, byte, mod3, min2 "
                               "and min4" ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the cube of a state of a Domain of the cube: the state, or that of a
// RelativeState [see RelativePDBDomain]

template< class S >
static const RubiksCube::state_type & cube_of( const S & s )
{
 if constexpr( std::is_same_v< S , RubiksCube::state_type > )
  return( s );
 else
  return( s.state );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the moves along the path p of states of a Domain of the cube

template< class S >
static std::vector< int > cube_moves( const std::vector< S > & p )
{
 std::vector< int > out;
 for( std::size_t i = 1 ; i < p.size() ; ++i ) {
  int m = 0;
  while( ( m < RubiksCube::moves ) &&
         ( RubiksCube::apply( cube_of( p[ i - 1 ] ) , m ) !=
           cube_of( p[ i ] ) ) )
   ++m;
  out.push_back( m );
  }
 return( out );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the tables of the heuristic heur with k edges stored as enc: for each,
// its group, objects, entries and bytes, and the histogram of its values
// (those of 4 bits for mod3, whose values are the same)

static nb::list rubik_table_info( unsigned edges , const std::string & heur ,
                                  const std::string & enc , unsigned threads ,
                                  const std::string & cache )
{
 const auto src = rubik_tables( edges , threads , cache ,
                                 enc.rfind( "min" , 0 ) == 0 );
 const RubiksCube d;
 return( with_rubik( d , src , heur , enc , [ & ]( const auto & ,
                                                   const auto & h ) {
  using T = typename std::remove_cvref_t< decltype( h ) >::PDB::table_type;
  nb::list out;
  for( std::size_t j = 0 ; j < h.pdbs().size() ; ++j ) {
   const auto & t = h.pdbs()[ j ].table();
   nb::dict x;
   x[ "group" ] = j ? 1 : 0;
   x[ "objects" ] = j ? edges : 8u;
   x[ "entries" ] = t.size();
   x[ "bytes" ] = t.bytes();
   if constexpr( T::relative )
    x[ "histogram" ] = src[ j ]->table().histogram();
   else
    x[ "histogram" ] = t.histogram();
   out.append( x );
   }
  return( out );
  } ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// IDA* (ida) on the cube v with the heuristic heur of k edges stored as
// enc: each iteration, from the heuristic of the cube to the cost, as a
// bounded depth-first search (the iterations of IDA*, as PDBBench --mode
// iter counts them), and the moves of the solution; or PIDA* (pida) on o
// threads workers, with the expansions of each

static nb::dict rubik_solve( const std::vector< int > & v ,
                             const std::string & heur , unsigned edges ,
                             const std::string & enc ,
                             const std::string & algo , unsigned threads ,
                             const std::string & cache , int bound )
{
 const auto src = rubik_tables( edges , threads , cache ,
                                 enc.rfind( "min" , 0 ) == 0 );
 const RubiksCube d( cube_state( v ) );
 return( with_rubik( d , src , heur , enc , [ & ]( const auto & e ,
                                                   const auto & h ) {
  nb::dict out;
  out[ "bytes" ] = h.bytes();
  out[ "h0" ] = int( e.heuristic( e.initial_state() ) );
  std::vector< state_t< std::remove_cvref_t< decltype( e ) > > > path;
  if( algo == "ida" ) {
   nb::list it;
   std::uint64_t expanded = 0 , generated = 0;
   int cost = -1;
   {
    nb::gil_scoped_release unlocked;
    for( int b = int( e.heuristic( e.initial_state() ) ) ; b <= bound ;
         ++b ) {
     const auto s = cost_bounded_dfs( e , b );
     expanded += s.stats.expanded;
     generated += s.stats.generated;
     nb::gil_scoped_acquire locked;
     it.append( nb::make_tuple( b , s.stats.expanded , s.stats.generated ) );
     if( s.solved() ) {
      cost = s.cost;
      path = s.path;
      break;
      }
     }
    }
   out[ "iterations" ] = it;
   out[ "expanded" ] = expanded;
   out[ "generated" ] = generated;
   out[ "cost" ] = cost;
   }
  else
   if( algo == "pida" ) {
    PIDAOptions po;
    po.threads = std::max( 1u , threads );
    using E = std::remove_cvref_t< decltype( e ) >;
    const ParallelIDAStar< E , ADS::ThreadPool > s( e , po );
    const auto sol = solve( s );
    out[ "cost" ] = sol.solved() ? int( sol.cost ) : -1;
    out[ "expanded" ] = sol.stats.expanded;
    out[ "generated" ] = sol.stats.generated;
    out[ "expanded_by" ] = sol.stats.expanded_by;
    out[ "iterations" ] = sol.stats.iterations;
    path = sol.path;
    }
   else
    throw( std::invalid_argument( "the searches of the cube are ida and "
                                  "pida" ) );
  out[ "moves" ] = cube_moves( path );
  return( out );
  } ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the heuristic heur with k edges stored as enc on each of the cubes

static std::vector< int > rubik_heuristics(
 const std::vector< std::vector< int > > & cubes , const std::string & heur ,
 unsigned edges , const std::string & enc , unsigned threads ,
 const std::string & cache )
{
 const auto src = rubik_tables( edges , threads , cache ,
                                 enc.rfind( "min" , 0 ) == 0 );
 const RubiksCube d;
 return( with_rubik( d , src , heur , enc , [ & ]( const auto & ,
                                                   const auto & h ) {
  std::vector< int > out;
  for( const auto & c : cubes )
   out.push_back( int( h( cube_state( c ) ) ) );
  return( out );
  } ) );
 }

#endif  // __EMSCRIPTEN__

/*--------------------------------------------------------------------------*/

NB_MODULE( _core , m )
{
 m.doc() = "The searches of PBeFS, with their traces";

 nb::class_< RunOptions >( m , "RunOptions" )
  .def( nb::init<>() )
  .def_rw( "algo" , &RunOptions::algo )
  .def_rw( "threads" , &RunOptions::threads )
  .def_rw( "dist" , &RunOptions::dist )
  .def_rw( "executor" , &RunOptions::executor )
  .def_rw( "slice" , &RunOptions::slice )
  .def_rw( "batch" , &RunOptions::batch )
  .def_rw( "cap" , &RunOptions::cap )
  .def_rw( "limit" , &RunOptions::limit )
  .def_rw( "weight" , &RunOptions::weight )
  .def_rw( "mask" , &RunOptions::mask )
  .def_rw( "block" , &RunOptions::block )
  .def_rw( "selection" , &RunOptions::selection )
  .def_rw( "locality" , &RunOptions::locality )
  .def_rw( "layout" , &RunOptions::layout )
  .def_rw( "dive" , &RunOptions::dive )
  .def_rw( "sample" , &RunOptions::sample )
  .def_rw( "seed" , &RunOptions::seed );

 m.def( "run_8puzzle" , &run_tiles< EightPuzzle > , nb::arg( "tiles" ) ,
        nb::arg( "heuristic" ) , nb::arg( "options" ) );
 m.def( "run_15puzzle" , &run_tiles< FifteenPuzzle > , nb::arg( "tiles" ) ,
        nb::arg( "heuristic" ) , nb::arg( "options" ) );
 m.def( "run_grid" , &run_grid , nb::arg( "rows" ) , nb::arg( "sx" ) ,
        nb::arg( "sy" ) , nb::arg( "gx" ) , nb::arg( "gy" ) ,
        nb::arg( "moves" ) , nb::arg( "heuristic" ) , nb::arg( "options" ) );
 m.def( "grid_owners" , &grid_owners , nb::arg( "rows" ) , nb::arg( "sx" ) ,
        nb::arg( "sy" ) , nb::arg( "gx" ) , nb::arg( "gy" ) ,
        nb::arg( "moves" ) , nb::arg( "heuristic" ) , nb::arg( "options" ) );
 m.def( "random_grid" , &random_grid , nb::arg( "width" ) ,
        nb::arg( "height" ) , nb::arg( "p" ) , nb::arg( "seed" ) );
 m.def( "heuristics_8puzzle" , &heuristics< EightPuzzle > ,
        nb::arg( "boards" ) , nb::arg( "heuristic" ) );
 m.def( "heuristics_15puzzle" , &heuristics< FifteenPuzzle > ,
        nb::arg( "boards" ) , nb::arg( "heuristic" ) );
 m.def( "run_hanoi" , &run_hanoi , nb::arg( "disks" ) , nb::arg( "start" ) ,
        nb::arg( "goal" ) , nb::arg( "partitions" ) , nb::arg( "options" ) );
 m.def( "heuristics_hanoi" , &heuristics_hanoi , nb::arg( "disks" ) ,
        nb::arg( "states" ) , nb::arg( "goal" ) , nb::arg( "partitions" ) );
 m.def( "run_knapsack" , &run_knapsack , nb::arg( "profits" ) ,
        nb::arg( "weights" ) , nb::arg( "capacity" ) ,
        nb::arg( "explicit_children" ) , nb::arg( "options" ) );
 nb::class_< KnapsackReplanner >( m , "KnapsackReplanner" )
  .def( nb::init< const std::vector< long > & , const std::vector< long > & ,
                  long , bool , const RunOptions & >() ,
        nb::arg( "profits" ) , nb::arg( "weights" ) , nb::arg( "capacity" ) ,
        nb::arg( "explicit_children" ) , nb::arg( "options" ) )
  .def( "solve" , &KnapsackReplanner::solve )
  .def( "scratch" , &KnapsackReplanner::scratch )
  .def( "set_capacity" , &KnapsackReplanner::set_capacity ,
        nb::arg( "capacity" ) )
  .def( "set_profit" , &KnapsackReplanner::set_profit , nb::arg( "item" ) ,
        nb::arg( "profit" ) )
  .def( "profit_range" , &KnapsackReplanner::profit_range ,
        nb::arg( "item" ) )
  .def( "profits" , &KnapsackReplanner::profits )
  .def( "weights" , &KnapsackReplanner::weights )
  .def( "capacity" , &KnapsackReplanner::capacity )
  .def( "optimum" , &KnapsackReplanner::optimum );
 m.def( "rubik_apply" , &rubik_apply , nb::arg( "cube" ) ,
        nb::arg( "moves" ) );
 m.def( "rubik_parse" , &rubik_parse , nb::arg( "text" ) );
 m.def( "rubik_walk" , &rubik_walk , nb::arg( "moves" ) , nb::arg( "seed" ) );
 #ifndef __EMSCRIPTEN__
  m.def( "rubik_table_info" , &rubik_table_info , nb::arg( "edges" ) ,
         nb::arg( "heuristic" ) , nb::arg( "encoding" ) ,
         nb::arg( "threads" ) , nb::arg( "cache" ) );
  m.def( "rubik_heuristics" , &rubik_heuristics , nb::arg( "cubes" ) ,
         nb::arg( "heuristic" ) , nb::arg( "edges" ) , nb::arg( "encoding" ) ,
         nb::arg( "threads" ) , nb::arg( "cache" ) );
  m.def( "rubik_solve" , &rubik_solve , nb::arg( "cube" ) ,
         nb::arg( "heuristic" ) , nb::arg( "edges" ) , nb::arg( "encoding" ) ,
         nb::arg( "algo" ) , nb::arg( "threads" ) , nb::arg( "cache" ) ,
         nb::arg( "bound" ) );
 #endif
 bind_replanner< int >( m , "GraphReplanner" );
 bind_replanner< double >( m , "GraphReplannerReal" );

 nb::list kinds;
 for( unsigned e = 0 ; e <= unsigned( TraceEvent::update ) ; ++e )
  kinds.append( trace_name( TraceEvent( e ) ) );
 m.attr( "EVENT_KINDS" ) = kinds;
 #ifdef __EMSCRIPTEN__
  m.attr( "HAS_THREADS" ) = false;
 #else
  m.attr( "HAS_THREADS" ) = true;
 #endif
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- End File core.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
