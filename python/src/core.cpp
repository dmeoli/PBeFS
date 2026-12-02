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

#include <stdexcept>

#include <string>

#include <utility>

#include <vector>

#include <nanobind/nanobind.h>

#include <nanobind/ndarray.h>

#include <nanobind/stl/string.h>

#include <nanobind/stl/vector.h>

#include "PBeFS/astar/AStar.h"

#include "PBeFS/astar/Distribution.h"

#include "PBeFS/astar/GreedySearch.h"

#include "PBeFS/astar/Grid.h"

#include "PBeFS/astar/HDAStar.h"

#include "PBeFS/astar/IDAStar.h"

#ifndef __EMSCRIPTEN__
 #include "PBeFS/astar/PatternDatabase.h"
#endif

#include "PBeFS/astar/SlidingTile.h"

#include "PBeFS/core/TraceRecorder.h"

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
 std::string algo = "astar";            // astar, idastar, greedy or hda
 unsigned threads = 1;                  // the workers of HDA*
 std::string dist = "Z";                // Z, A, H or P
 std::string executor = "interleaved";  // interleaved or threads
 unsigned slice = 1;                    // turns of a worker in a row
 std::size_t batch = 1;                 // nodes in a message
 std::size_t cap = 1 << 20;             // events recorded, 0 none
 std::size_t limit = 0;                 // nodes stored, 0 none
 double weight = 1;                     // the weight of A*
 std::uint32_t mask = trace_all;        // the kinds of events recorded
 int block = 4;                         // the blocks of the grid (AZH)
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
                 : sol.status == Status::unsolvable ? "unsolvable" : "limit";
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
 s[ "iterations" ] = st.iterations;
 s[ "seconds" ] = st.seconds;
 s[ "expanded_by" ] = st.expanded_by;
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
// HDA* of D with the distribution Dist on the executor of o

template< class D , class Dist >
static nb::dict run_hda( const D & d , const RunOptions & o ,
                         const ParallelOptions & po )
{
 Recorder rec( StateId() , o.cap , o.mask );
 const Dist z( d );
 if( o.executor == "interleaved" ) {
  using R = OrderedRecorder;
  R obs( rec );
  InterleavedExecutor ex( po.threads , o.slice );
  HDAStar< D , Dist , InterleavedExecutor , default_open_t< D > , R > s(
   d , z , po );
  s.set_executor( ex );
  s.set_observer( obs );
  const auto sol = solve( s );
  return( result_dict< D >( sol , rec , obs.ordered() ) );
  }
 #ifndef __EMSCRIPTEN__
  if( o.executor == "threads" ) {
   HDAStar< D , Dist , ADS::ThreadPool , default_open_t< D > , Recorder > s(
    d , z , po );
   s.set_observer( rec );
   const auto sol = solve( s );
   return( result_dict< D >( sol , rec , rec.merged() ) );
   }
 #endif
 throw( std::invalid_argument( "unknown or unavailable executor " +
                               o.executor ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the search o.algo on the Domain d

template< class D >
static nb::dict run( const D & d , const RunOptions & o )
{
 ParallelOptions po;
 po.threads = o.threads;
 po.batch = o.batch;
 po.flush_period = 1;
 po.node_limit = o.limit;
 po.weight = o.weight;
 if( o.algo == "astar" ) {
  Recorder rec( StateId() , o.cap , o.mask );
  OrderedRecorder obs( rec );
  AStar< D , default_open_t< D > , OrderedRecorder > s( d , po );
  s.set_observer( obs );
  const auto sol = solve( s );
  return( result_dict< D >( sol , rec , obs.ordered() ) );
  }
 if( o.algo == "idastar" ) {
  Recorder rec( StateId() , o.cap , o.mask );
  OrderedRecorder obs( rec );
  IDAStar< D , OrderedRecorder > s( d , po );
  s.set_observer( obs );
  const auto sol = solve( s );
  return( result_dict< D >( sol , rec , obs.ordered() ) );
  }
 if( o.algo == "greedy" ) {
  // GreedySearch calls no observer: the counters and the path only
  Recorder rec( StateId() , o.cap , o.mask );
  rec.on_start( 1 );
  GreedyOptions go;
  go.node_limit = o.limit;
  GreedySearch< D > s( d , go );
  const auto sol = solve( s );
  return( result_dict< D >( sol , rec , {} ) );
  }
 if( o.algo == "hda" ) {
  if( o.dist == "H" )
   return( run_hda< D , StateHashDistribution< D > >( d , o , po ) );
  if constexpr( FeatureDomain< D > )
   if( o.dist == "Z" )
    return( run_hda< D , ZobristDistribution< D > >( d , o , po ) );
  if constexpr( AbstractFeatureDomain< D > )
   if( o.dist == "A" )
    return( run_hda< D , AbstractZobristDistribution< D > >( d , o , po ) );
  if constexpr( PerfectHashDomain< D > )
   if( o.dist == "P" )
    return( run_hda< D , PerfectHashDistribution< D > >( d , o , po ) );
  throw( std::invalid_argument( "the distribution " + o.dist +
                                " does not apply to this domain" ) );
  }
 throw( std::invalid_argument( "unknown algorithm " + o.algo ) );
 }

#ifndef __EMSCRIPTEN__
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
#endif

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
 #ifndef __EMSCRIPTEN__
  if constexpr( P::cells == 16 )
   if( ( h == "555" ) || ( h == "663" ) )
    return( f( SlidingTilePDB< 4 , 4 >( b , pdb15( h ) ) ) );
 #endif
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
// the owner among p workers of each cell of the grid by the distribution
// dist (Z, A, H or P), row by row, -1 for a blocked cell

static std::vector< int > grid_owners(
 const std::vector< std::string > & rows , int moves ,
 const std::string & dist , unsigned p , int block )
{
 const GridMap m = grid_map( rows );
 const int w = m.width() , hh = m.height();
 int sx = -1 , sy = 0;
 for( int k = 0 ; ( k < w * hh ) && ( sx < 0 ) ; ++k )
  if( m.cost( k % w , k / w ) ) {
   sx = k % w;
   sy = k / w;
   }
 if( sx < 0 )
  throw( std::invalid_argument( "the grid has no free cell" ) );
 const auto owners = [ & ]( const auto & g ) {
  using G = std::remove_cvref_t< decltype( g ) >;
  std::vector< int > out( std::size_t( w ) * hh , -1 );
  const auto fill = [ & ]( const auto & z ) {
   for( int y = 0 ; y < hh ; ++y )
    for( int x = 0 ; x < w ; ++x )
     if( m.cost( x , y ) )
      out[ std::size_t( y ) * w + x ] = int( z.owner(
       state_t< G >( std::size_t( y ) * w + x ) , p ) );
   };
  if( dist == "Z" )
   fill( ZobristDistribution< G >( g ) );
  else
   if( dist == "A" )
    fill( AbstractZobristDistribution< G >( g ) );
   else
    if( dist == "H" )
     fill( StateHashDistribution< G >( g ) );
    else
     if( dist == "P" )
      fill( PerfectHashDistribution< G >( g ) );
     else
      throw( std::invalid_argument( "unknown distribution " + dist ) );
  return( out );
  };
 if( moves == 4 )
  return( owners( Grid< 4 >( m , sx , sy , sx , sy , block ) ) );
 if( moves == 8 )
  return( owners( Grid< 8 >( m , sx , sy , sx , sy , block ) ) );
 throw( std::invalid_argument( "the grid has 4 or 8 moves" ) );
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
/*--------------------------------- MODULE ---------------------------------*/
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
  .def_rw( "block" , &RunOptions::block );

 m.def( "run_8puzzle" , &run_tiles< EightPuzzle > , nb::arg( "tiles" ) ,
        nb::arg( "heuristic" ) , nb::arg( "options" ) );
 m.def( "run_15puzzle" , &run_tiles< FifteenPuzzle > , nb::arg( "tiles" ) ,
        nb::arg( "heuristic" ) , nb::arg( "options" ) );
 m.def( "run_grid" , &run_grid , nb::arg( "rows" ) , nb::arg( "sx" ) ,
        nb::arg( "sy" ) , nb::arg( "gx" ) , nb::arg( "gy" ) ,
        nb::arg( "moves" ) , nb::arg( "heuristic" ) , nb::arg( "options" ) );
 m.def( "grid_owners" , &grid_owners , nb::arg( "rows" ) ,
        nb::arg( "moves" ) , nb::arg( "dist" ) , nb::arg( "p" ) ,
        nb::arg( "block" ) );
 m.def( "heuristics_8puzzle" , &heuristics< EightPuzzle > ,
        nb::arg( "boards" ) , nb::arg( "heuristic" ) );
 m.def( "heuristics_15puzzle" , &heuristics< FifteenPuzzle > ,
        nb::arg( "boards" ) , nb::arg( "heuristic" ) );
 m.def( "random_grid" , &random_grid , nb::arg( "width" ) ,
        nb::arg( "height" ) , nb::arg( "p" ) , nb::arg( "seed" ) );

 nb::list kinds;
 for( unsigned e = 0 ; e <= unsigned( TraceEvent::prune ) ; ++e )
  kinds.append( trace_name( TraceEvent( e ) ) );
 m.attr( "EVENT_KINDS" ) = kinds;
 // the pattern databases need the ADS of a later commit in WebAssembly,
 // whose words have 32 bits
 #ifdef __EMSCRIPTEN__
  m.attr( "HAS_THREADS" ) = false;
  m.attr( "HAS_PDB" ) = false;
 #else
  m.attr( "HAS_THREADS" ) = true;
  m.attr( "HAS_PDB" ) = true;
 #endif
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- End File core.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
