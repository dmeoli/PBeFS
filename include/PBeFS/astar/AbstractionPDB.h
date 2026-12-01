/*--------------------------------------------------------------------------*/
/*------------------------ File AbstractionPDB.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the pattern databases of any abstraction whose states are
 * ranked, i.e., indexed by the integers \f$ [ 0 , N ) \f$: the concept
 * AbstractSpace, the construction of the table of the distances to the
 * abstract goals by a backward search on the workers of an executor, and
 * the class template AbstractionTable, which stores the distances in 4 or 8
 * bits each, or the least distance of each group of C consecutive ranks,
 * and saves them to a file, and the class Mod3Table, which stores them
 * modulo 3 in 1.6 bits each.
 *
 * The construction is the algorithm of Dial (1969) on the table itself: the
 * entries of value d are final when the layer d is scanned, since every
 * edge costs at least 1, and each of them lowers its predecessors to
 * d + c. The table is cut in blocks of \f$ 2^{14} \f$ entries, each with the
 * least value not yet scanned, so that a layer skips the blocks that have
 * none of its entries, which are most of them in the first and last
 * layers:
 *
 * \code{.unparsed}
 *  1  procedure DISTANCES(S)
 *  2     h[r] ← ∞ for each r ∈ [0, N);  h[g] ← 0 for each goal g
 *  3     lo[B] ← least h of the block B;  next[B] ← ∞
 *  4     d ← 0
 *  5     while d < ∞ do
 *  6        for each block B with lo[B] ≤ d do          ▷ in parallel
 *  7           m ← ∞
 *  8           for each r ∈ B do
 *  9              if h[r] = d then
 * 10                 for each predecessor r' of r, by an edge of cost c, do
 * 11                    if d + c < h[r'] then          ▷ by compare-and-swap
 * 12                       h[r'] ← d + c
 *                          next[B(r')] ← min(next[B(r')], d + c)
 * 13              else if d < h[r] < ∞ then m ← min(m, h[r])
 * 14           lo[B] ← m
 * 15        lo[B] ← min(lo[B], next[B]);  next[B] ← ∞ for each block B
 * 16        d ← min_B lo[B]
 * \endcode
 *
 * The writes of a layer go to next (line 12) and not to lo, which the
 * workers read during the layer: a block scanned at line 14 forgets the
 * entries lowered after it read them, and line 15 brings them back. With
 * unit costs this is the breadth-first search by layers of the pattern
 * databases of the sliding-tile puzzles [see PatternDatabase.h]; with
 * integer costs it is a uniform-cost search. The entries that no goal
 * reaches keep the value 255, and an abstract state that a state of the
 * Domain maps to is never one of them.
 *
 * When every edge costs 1 and the edge \f$ ( r' , r ) \f$ comes with the
 * edge \f$ ( r , r' ) \f$, the distances \f$ h \f$ of two neighbors differ
 * by at most one, and their residues modulo 3 are enough (Breyer and Korf,
 * AAAI 2010): the distance of a neighbor follows from that of the rank and
 * from the residue of the neighbor, and the distance of a rank from the
 * residues alone, by a descent along the neighbors one step closer to a
 * goal:
 *
 * \code{.unparsed}
 *  1  function CHILD-H(h, x)          ▷ x = h(r') mod 3, r' a neighbor of r
 *  2     return h + ((x − h + 1) mod 3) − 1      ▷ h = h(r)
 *
 *  1  function EXACT(r)
 *  2     v ← 0
 *  3     while r is not a goal do
 *  4        r ← a neighbor r' of r with h(r') mod 3 = (h(r) − 1) mod 3
 *  5        v ← v + 1
 *  6     return v
 * \endcode
 *
 * The residue \f$ x \f$ tells the three cases apart, since the differences
 * \f$ h( r' ) - h( r ) \in \{ -1 , 0 , 1 \} \f$ have three distinct
 * residues; a neighbor with the residue of line 4 is one step closer to a
 * goal, and one exists on a path of least cost, so that the descent takes
 * exactly \f$ h( r ) \f$ steps.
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

#ifndef __PBeFS_AbstractionPDB
 #define __PBeFS_AbstractionPDB
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <concepts>

#include <cstddef>

#include <cstdint>

#include <filesystem>

#include <fstream>

#include <functional>

#include <iterator>

#include <memory>

#include <random>

#include <span>

#include <stdexcept>

#include <string>

#include <thread>

#include <vector>

#include "PBeFS/core/SearchUtils.h"

#include "ADS/succinct/PackedArray.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONCEPTS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// a callable accepting a rank, used only to state the concepts
 struct rank_sink {
  void operator()( std::uint64_t ) const noexcept {}
  };

 /// a callable accepting a rank and the cost of an edge, used only to
 /// state the concepts
 struct rank_cost_sink {
  void operator()( std::uint64_t , unsigned ) const noexcept {}
  };

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/// an abstract space whose states are the ranks [ 0 , size() )
/** for_each_goal( f ) calls f( r ) for each abstract goal r, and
 * for_each_predecessor( r , f ) calls f( r' , c ) for each edge ( r' , r ) of
 * cost c, an integer from 1 to 254; the edges are those of the abstraction
 * of the moves of a Domain, so that the distance of the image of a state is
 * at most the cost of its path to a goal. Both are const and may be called
 * by many threads at once. */

//! [heuristics-sig-abstractspace]
template< class S >
concept AbstractSpace = requires( const S & s , std::uint64_t r ) {
 { s.size() } -> std::convertible_to< std::uint64_t >;
 s.for_each_goal( detail::rank_sink{} );
 s.for_each_predecessor( r , detail::rank_cost_sink{} );
 };
//! [heuristics-sig-abstractspace]

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the distances of the states of space to its goals, one byte each
/** Runs DISTANCES [see the file header] on \p threads workers of Executor
 * (all the cores if 0); an entry that no goal reaches is 255. Throws
 * std::logic_error if a distance would exceed 254. */

template< ADS::WorkerExecutor Executor = ADS::ThreadPool , AbstractSpace S >
[[nodiscard]] std::vector< std::uint8_t > abstract_distances(
 const S & space , unsigned threads = 0 )
{
 if( threads == 0 )
  threads = std::max( 1u , std::thread::hardware_concurrency() );
 constexpr std::uint8_t unseen = 0xFF;
 constexpr unsigned shift = 14;
 const std::uint64_t n = space.size();
 const std::uint64_t nb = ( n + ( std::uint64_t( 1 ) << shift ) - 1 ) >> shift;
 std::vector< std::uint8_t > h( n , unseen );
 std::vector< std::uint8_t > lo( nb , unseen );
 std::unique_ptr< std::atomic< std::uint8_t >[] > next(
  new std::atomic< std::uint8_t >[ nb ] );
 for( std::uint64_t b = 0 ; b < nb ; ++b )
  next[ b ].store( unseen , std::memory_order_relaxed );
 space.for_each_goal( [ & ]( std::uint64_t g ) {
  h[ g ] = 0;
  lo[ g >> shift ] = 0;
  } );

 for( unsigned d = 0 ; d < unseen ; ) {
  std::atomic< std::uint64_t > cursor{ 0 };
  std::atomic< bool > deep{ false };
  run_workers< Executor >( nullptr , threads , [ & ]( unsigned ) {
   for( ; ; ) {
    const std::uint64_t b = cursor.fetch_add( 1 , std::memory_order_relaxed );
    if( b >= nb )
     break;
    if( lo[ b ] > d )
     continue;
    unsigned m = unseen;
    const std::uint64_t e = std::min( n , ( b + 1 ) << shift );
    for( std::uint64_t r = b << shift ; r < e ; ++r ) {
     const unsigned v = std::atomic_ref< std::uint8_t >( h[ r ] ).load(
                         std::memory_order_relaxed );
     if( v == d )
      space.for_each_predecessor( r , [ & ]( std::uint64_t q , unsigned c ) {
       const unsigned nv = d + c;
       if( nv >= unseen ) {
        deep.store( true , std::memory_order_relaxed );
        return;
        }
       std::atomic_ref< std::uint8_t > x( h[ q ] );
       for( std::uint8_t o = x.load( std::memory_order_relaxed ) ; nv < o ; )
        if( x.compare_exchange_weak( o , std::uint8_t( nv ) ,
                                     std::memory_order_relaxed ) ) {
         std::atomic< std::uint8_t > & w = next[ q >> shift ];
         for( std::uint8_t t = w.load( std::memory_order_relaxed ) ;
              nv < t ; )
          if( w.compare_exchange_weak( t , std::uint8_t( nv ) ,
                                       std::memory_order_relaxed ) )
           break;
         break;
         }
       } );
     else
      if( ( v > d ) && ( v < m ) )
       m = v;
     }
    lo[ b ] = std::uint8_t( m );
    }
   } );
  if( deep.load() )
   throw( std::logic_error( "abstract_distances: a distance beyond 254" ) );
  unsigned least = unseen;
  for( std::uint64_t b = 0 ; b < nb ; ++b ) {
   lo[ b ] = std::min( lo[ b ] , next[ b ].load( std::memory_order_relaxed ) );
   next[ b ].store( unseen , std::memory_order_relaxed );
   least = std::min< unsigned >( least , lo[ b ] );
   }
  if( least <= d )
   throw( std::logic_error( "abstract_distances: an edge of cost 0" ) );
  d = least;
  }
 return( h );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- THE TABLE FILES -----------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// appends the k low bytes of x to b, the lowest first
 inline void table_put( std::vector< std::uint8_t > & b , std::uint64_t x ,
                        int k ) {
  for( int i = 0 ; i < k ; ++i )
   b.push_back( std::uint8_t( x >> ( 8 * i ) ) );
  }

 /// the integer of the k bytes at b, the lowest first
 [[nodiscard]] inline std::uint64_t table_get( const std::uint8_t * b ,
                                               int k ) noexcept {
  std::uint64_t x = 0;
  for( int i = 0 ; i < k ; ++i )
   x |= std::uint64_t( b[ i ] ) << ( 8 * i );
  return( x );
  }

 /// the checksum of the n bytes at b, by words of 8 bytes
 [[nodiscard]] inline std::uint64_t table_checksum( const std::uint8_t * b ,
                                                    std::size_t n ) noexcept {
  std::uint64_t h = ADS::splitmix64( 0x5042654653414253ULL ^ n );
  std::size_t i = 0;
  for( ; i + 8 <= n ; i += 8 )
   h = ADS::splitmix64( h ^ table_get( b + i , 8 ) ) + i;
  if( i < n )
   h = ADS::splitmix64( h ^ table_get( b + i , int( n - i ) ) );
  return( h );
  }

 /// the first bytes of a file: the magic "PBeFSABS", the version, the code
 /// of the entries, the key, the number of the entries and, from the
 /// version 2 on, the ranks per entry
 [[nodiscard]] inline std::vector< std::uint8_t > table_header(
  std::uint32_t version , std::uint32_t code , std::uint64_t key ,
  std::uint64_t n , std::uint64_t group ) {
  std::vector< std::uint8_t > b = { 'P' , 'B' , 'e' , 'F' , 'S' , 'A' , 'B' ,
                                    'S' };
  table_put( b , version , 4 );
  table_put( b , code , 4 );
  table_put( b , key , 8 );
  table_put( b , n , 8 );
  if( version >= 2 )
   table_put( b , group , 8 );
  return( b );
  }

 /// appends the checksum of b to b and writes it to the file path, by a
 /// temporary file in the same directory renamed over path; the name of
 /// the temporary file has the hash of the thread and a random number, so
 /// that two threads, or two processes, that save the same table at once
 /// write two different files, and path ends as the one renamed last
 inline void table_write( const std::string & path ,
                          std::vector< std::uint8_t > & b ,
                          const char * who ) {
  table_put( b , table_checksum( b.data() , b.size() ) , 8 );
  const std::string tmp = path + ".tmp" +
                          std::to_string( std::hash< std::thread::id >()(
                                           std::this_thread::get_id() ) ) +
                          "." + std::to_string( std::random_device()() );
  {
   std::ofstream out( tmp , std::ios::binary | std::ios::trunc );
   out.write( reinterpret_cast< const char * >( b.data() ) ,
              std::streamsize( b.size() ) );
   if( ! out )
    throw( std::runtime_error( std::string( who ) + "::save: cannot write " +
                               tmp ) );
   }
  std::filesystem::rename( tmp , path );
  }

 /// the bytes of the file path, checked to be the header head followed by
 /// payload bytes and by their checksum; throws std::runtime_error if the
 /// file cannot be read, or if its length, checksum or header are wrong
 [[nodiscard]] inline std::vector< std::uint8_t > table_read(
  const std::string & path , const std::vector< std::uint8_t > & head ,
  std::uint64_t payload , const char * who ) {
  const std::string w = std::string( who ) + "::load: ";
  std::ifstream in( path , std::ios::binary );
  if( ! in )
   throw( std::runtime_error( w + "cannot read " + path ) );
  std::vector< std::uint8_t > b( ( std::istreambuf_iterator< char >( in ) ) ,
                                 std::istreambuf_iterator< char >() );
  if( b.size() != head.size() + payload + 8 )
   throw( std::runtime_error( w + path + " has a wrong length" ) );
  if( table_get( b.data() + b.size() - 8 , 8 ) !=
      table_checksum( b.data() , b.size() - 8 ) )
   throw( std::runtime_error( w + path + " is corrupted (checksum)" ) );
  if( ! std::equal( head.begin() , head.end() , b.begin() ) )
   throw( std::runtime_error( w + path + " holds another table" ) );
  return( b );
  }

 /// the table T from the file dir / name with the key, or built from the
 /// distances that make() returns and saved there (dir created if needed);
 /// "" as dir saves nothing
 template< class T , class Make >
 [[nodiscard]] T table_cached( const std::string & dir ,
                               const std::string & name , std::uint64_t key ,
                               std::uint64_t n , Make && make ) {
  namespace fs = std::filesystem;
  if( dir.empty() )
   return( T( make() ) );
  const fs::path f = fs::path( dir ) / name;
  if( fs::exists( f ) )
   try {
    return( T::load( f.string() , key , n ) );
    }
   catch( std::runtime_error & ) {}            // built again below
  fs::create_directories( dir );
  T t( make() );
  t.save( f.string() , key );
  return( t );
  }

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS AbstractionTable -------------------------*/
/*--------------------------------------------------------------------------*/
/// the distances of an abstraction, B bits per entry (4 or 8), each entry
/// the least distance of a group of C consecutive ranks
/** The values above \f$ 2^B - 1 \f$ are stored as \f$ 2^B - 1 \f$, which
 * keeps the table admissible; with B = 4 the tables of Rubik's cube of
 * Korf (1997) take half a byte per entry, as in his paper. With C > 1 the
 * entry \f$ \lfloor r / C \rfloor \f$ holds \f$ \min \{ h( r' ) :
 * \lfloor r' / C \rfloor = \lfloor r / C \rfloor \} \f$, the compression
 * by division of Felner, Korf, Meshulam and Holte (JAIR 2007): the value of
 * a rank is at most its distance, hence admissible, in \f$ B / C \f$ bits
 * per rank, but a table so compressed is not consistent in general. A
 * table is saved with a key that its owner computes from the abstraction
 * (the goal, the pattern, the ranking), and is loaded only with the same
 * key. */

template< unsigned B = 8 , unsigned C = 1 >
class AbstractionTable {

 static_assert( ( B == 4 ) || ( B == 8 ) , "AbstractionTable: 4 or 8 bits" );
 static_assert( C >= 1 , "AbstractionTable: at least one rank per entry" );

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 static constexpr unsigned bits = B;            ///< bits per entry
 static constexpr unsigned group = C;           ///< ranks per entry
 static constexpr bool relative = false;        ///< absolute values

 /// the version of the format of the files (2 adds the ranks per entry)
 static constexpr std::uint32_t file_version = C == 1 ? 1 : 2;

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// the empty table
 AbstractionTable( void ) = default;

 /// the table of the distances h, as abstract_distances() gives them
 explicit AbstractionTable( const std::vector< std::uint8_t > & h )
  : AbstractionTable( h.size() , [ & ]( std::uint64_t r ) {
     return( unsigned( h[ r ] ) );
     } ) {}

 /// the table of the n distances f( r ), r in [ 0 , n ), f( r ) at most
 /// 255; f may throw, and the exception goes through
 template< class F >
 AbstractionTable( std::uint64_t n , F && f )
  : f_entries( std::size_t( groups( n ) ) , 0 ) , f_n( n ) {
  for( std::uint64_t g = 0 ; g < groups( n ) ; ++g ) {
   unsigned m = 255;
   const std::uint64_t e = std::min( n , ( g + 1 ) * C );
   for( std::uint64_t r = g * C ; r < e ; ++r )
    m = std::min( m , unsigned( f( r ) ) );
   f_entries.set( std::size_t( g ) , m );
   }
  }

/*-------------------------------- LOOKUPS ---------------------------------*/
 /// the value of the rank r

 [[nodiscard]] unsigned operator[]( std::uint64_t r ) const noexcept {
  return( unsigned( f_entries.get( std::size_t( r / C ) ) ) );
  }

/*---------------------- METHODS FOR READING THE DATA ----------------------*/
 /// the number of the ranks

 [[nodiscard]] std::uint64_t size( void ) const noexcept { return( f_n ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the bytes of the entries

 [[nodiscard]] std::size_t bytes( void ) const noexcept {
  return( f_entries.bytes() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the number of the ranks of each value, 0 to \f$ 2^B - 1 \f$ (each
 /// entry counted once for each rank of its group)

 [[nodiscard]] std::vector< std::uint64_t > histogram( void ) const {
  std::vector< std::uint64_t > c( std::size_t( 1 ) << B , 0 );
  for( std::uint64_t g = 0 ; g < groups( f_n ) ; ++g )
   c[ std::size_t( f_entries.get( std::size_t( g ) ) ) ] +=
    std::min< std::uint64_t >( C , f_n - g * C );
  return( c );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the part of the name of a file that tells the table: B, then "c" and
 /// C if C > 1

 [[nodiscard]] static std::string tag( void ) {
  return( std::to_string( B ) +
          ( C == 1 ? std::string() : "c" + std::to_string( C ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the words that the key of a file adds for the table: B, and C if
 /// C > 1

 [[nodiscard]] static std::vector< std::uint64_t > key_words( void ) {
  if( C == 1 )
   return( std::vector< std::uint64_t >{ B } );
  return( std::vector< std::uint64_t >{ B , C } );
  }

/*------------------------------ PERSISTENCE -------------------------------*/
 /// writes the table to the file path with the given key
 /** The file holds, in little-endian order, the magic "PBeFSABS", the
  * version of the format, B, the key, the number of the ranks, C if
  * C > 1, the words of the entries and a checksum of all that precedes
  * it; it is written to a temporary file in the same directory, then
  * renamed over path. */

 void save( const std::string & path , std::uint64_t key ) const {
  std::vector< std::uint8_t > b = detail::table_header( file_version , B ,
                                                        key , f_n , C );
  for( std::uint64_t w : f_entries.words() )
   detail::table_put( b , w , 8 );
  detail::table_write( path , b , "AbstractionTable" );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// reads the table of n ranks with the key from the file path
 /** Throws std::runtime_error if the file cannot be read, if its magic,
  * version, checksum or length are wrong, or if it holds another table. */

 [[nodiscard]] static AbstractionTable load( const std::string & path ,
                                             std::uint64_t key ,
                                             std::uint64_t n ) {
  const auto head = detail::table_header( file_version , B , key , n , C );
  const std::uint64_t words = ( groups( n ) * B + 63 ) / 64;
  const auto b = detail::table_read( path , head , 8 * words ,
                                     "AbstractionTable" );
  std::vector< std::uint64_t > w( words );
  for( std::uint64_t i = 0 ; i < words ; ++i )
   w[ i ] = detail::table_get( b.data() + head.size() + 8 * i , 8 );
  AbstractionTable t;
  t.f_entries = ADS::PackedArray< B , true >(
   std::span< const std::uint64_t >( w ) , std::size_t( groups( n ) ) );
  t.f_n = n;
  return( t );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the table from the file dir / name with the key, or built by make()
 /// and saved there (dir created if needed); "" as dir saves nothing

 template< class Make >
 [[nodiscard]] static AbstractionTable cached( const std::string & dir ,
                                               const std::string & name ,
                                               std::uint64_t key ,
                                               std::uint64_t n ,
                                               Make && make ) {
  return( detail::table_cached< AbstractionTable >( dir , name , key , n ,
                                                    make ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the checksum of the n bytes at b, by words of 8 bytes

 [[nodiscard]] static std::uint64_t checksum( const std::uint8_t * b ,
                                              std::size_t n ) noexcept {
  return( detail::table_checksum( b , n ) );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 // the number of the entries of n ranks
 [[nodiscard]] static std::uint64_t groups( std::uint64_t n ) noexcept {
  return( ( n + C - 1 ) / C );
  }

 ADS::PackedArray< B , true > f_entries;        ///< the entries
 std::uint64_t f_n = 0;                         ///< the ranks

 };  // end( class( AbstractionTable ) )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS Mod3Table -----------------------------*/
/*--------------------------------------------------------------------------*/
/// the distances of an abstraction modulo 3, five in a byte
/** The byte holds \f$ \sum_{j < 5} x_j 3^j \f$ for the residues
 * \f$ x_j = h( r ) \bmod 3 \f$ of five consecutive ranks, i.e.,
 * \f$ 8 / 5 = 1.6 \f$ bits per rank (Breyer and Korf, AAAI 2010), in the
 * TritArray of ADS. The distance of a rank is not stored, and it is
 * found in either of two ways, both of which need an abstract space whose
 * edges cost 1 and whose edge \f$ ( r' , r ) \f$ comes with the edge
 * \f$ ( r , r' ) \f$, so that the distances of two neighbors differ by at
 * most one: from that of a neighbor and the two residues [see
 * relative_step()], or from the residues alone, by a descent to a goal
 * [see relative_value()]. The ranks that no goal reaches have the residue
 * of 255, i.e., 0, and a state of the Domain never maps to them. */

class Mod3Table {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 static constexpr bool relative = true;         ///< relative values
 static constexpr unsigned modulus = 3;         ///< values modulo 3

 /// the version of the format of the files
 static constexpr std::uint32_t file_version = 2;

 /// the code of the entries in a file
 static constexpr std::uint32_t code = 3;

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// the empty table
 Mod3Table( void ) = default;

 /// the table of the distances h, as abstract_distances() gives them
 explicit Mod3Table( const std::vector< std::uint8_t > & h )
  : Mod3Table( h.size() , [ & ]( std::uint64_t r ) {
     return( unsigned( h[ r ] ) );
     } ) {}

 /// the table of the n distances f( r ), r in [ 0 , n ); f may throw, and
 /// the exception goes through
 template< class F >
 Mod3Table( std::uint64_t n , F && f ) {
  ADS::Sequential ex;
  f_data = ADS::TritArray( ex , std::size_t( n ) , [ & ]( std::size_t r ) {
   return( unsigned( f( std::uint64_t( r ) ) ) % 3 );
   } );
  }

/*-------------------------------- LOOKUPS ---------------------------------*/
 /// the residue modulo 3 of the distance of the rank r

 [[nodiscard]] unsigned residue( std::uint64_t r ) const noexcept {
  return( f_data.get( std::size_t( r ) ) );
  }

/*---------------------- METHODS FOR READING THE DATA ----------------------*/
 /// the number of the ranks

 [[nodiscard]] std::uint64_t size( void ) const noexcept {
  return( f_data.size() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the bytes of the entries

 [[nodiscard]] std::size_t bytes( void ) const noexcept {
  return( f_data.bytes() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the part of the name of a file that tells the table

 [[nodiscard]] static std::string tag( void ) { return( "mod3" ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the words that the key of a file adds for the table

 [[nodiscard]] static std::vector< std::uint64_t > key_words( void ) {
  return( std::vector< std::uint64_t >{ 0x6d6f6433 , code } );
  }

/*------------------------------ PERSISTENCE -------------------------------*/
 /// writes the table to the file path with the given key
 /** The file is that of AbstractionTable, with the version 2, the code 3
  * in place of B, a rank per entry and the bytes of the residues [see
  * AbstractionTable::save()]. */

 void save( const std::string & path , std::uint64_t key ) const {
  std::vector< std::uint8_t > b = detail::table_header( file_version , code ,
                                                        key , size() , 1 );
  b.insert( b.end() , f_data.data().begin() , f_data.data().end() );
  detail::table_write( path , b , "Mod3Table" );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// reads the table of n ranks with the key from the file path
 /** Throws std::runtime_error as AbstractionTable::load(), and if a byte
  * is not below \f$ 3^5 = 243 \f$. */

 [[nodiscard]] static Mod3Table load( const std::string & path ,
                                      std::uint64_t key , std::uint64_t n ) {
  const auto head = detail::table_header( file_version , code , key , n , 1 );
  const auto b = detail::table_read( path , head , ( n + 4 ) / 5 ,
                                     "Mod3Table" );
  const std::uint8_t * p = b.data() + head.size();
  for( std::uint64_t i = 0 ; i < ( n + 4 ) / 5 ; ++i )
   if( p[ i ] >= 243 )
    throw( std::runtime_error( "Mod3Table::load: " + path +
                               " has a bad byte" ) );
  static constexpr unsigned power[ 5 ] = { 1 , 3 , 9 , 27 , 81 };
  ADS::Sequential ex;
  Mod3Table t;
  t.f_data = ADS::TritArray( ex , std::size_t( n ) , [ & ]( std::size_t r ) {
   return( p[ r / 5 ] / power[ r % 5 ] % 3 );
   } );
  return( t );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the table from the file dir / name with the key, or built by make()
 /// and saved there (dir created if needed); "" as dir saves nothing

 template< class Make >
 [[nodiscard]] static Mod3Table cached( const std::string & dir ,
                                        const std::string & name ,
                                        std::uint64_t key , std::uint64_t n ,
                                        Make && make ) {
  return( detail::table_cached< Mod3Table >( dir , name , key , n , make ) );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 ADS::TritArray f_data;                         ///< five residues a byte

 };  // end( class( Mod3Table ) )

/*--------------------------------------------------------------------------*/
/*------------------------ THE RELATIVE ENCODINGS --------------------------*/
/*--------------------------------------------------------------------------*/
/// the distance of a neighbor of a rank of distance h, from h and the
/// residue x of the neighbor modulo M (CHILD-H of the file header)

template< unsigned M = 3 >
[[nodiscard]] constexpr unsigned relative_step( unsigned h , unsigned x )
 noexcept
{
 return( h + ( x + M + 1 - h % M ) % M - 1 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the distance of the rank r of space from the residues of table alone
/** EXACT of the file header: from r, each step goes to a neighbor, by an
 * edge of cost 1, whose residue is that of the current rank minus 1
 * modulo T::modulus, until a goal is reached, and the number of the steps
 * is the distance. Throws std::logic_error if no such neighbor exists,
 * i.e., if the edges of space do not cost 1 or do not come in pairs, or
 * if the descent takes more than 254 steps. */

template< AbstractSpace S , class T >
[[nodiscard]] unsigned relative_value( const S & space , const T & table ,
                                       std::uint64_t r )
{
 constexpr unsigned M = T::modulus;
 std::vector< std::uint64_t > goals;
 space.for_each_goal( [ & ]( std::uint64_t g ) { goals.push_back( g ); } );
 unsigned v = 0;
 while( std::find( goals.begin() , goals.end() , r ) == goals.end() ) {
  const unsigned want = ( table.residue( r ) + M - 1 ) % M;
  bool found = false;
  std::uint64_t next = 0;
  space.for_each_predecessor( r , [ & ]( std::uint64_t q , unsigned c ) {
   if( ! found && ( c == 1 ) && ( table.residue( q ) == want ) ) {
    next = q;
    found = true;
    }
   } );
  if( ( ! found ) || ( ++v > 254 ) )
   throw( std::logic_error( "relative_value: no neighbor one step closer "
                            "to a goal" ) );
  r = next;
  }
 return( v );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_AbstractionPDB */

/*--------------------------------------------------------------------------*/
/*----------------------- End File AbstractionPDB.h ------------------------*/
/*--------------------------------------------------------------------------*/
