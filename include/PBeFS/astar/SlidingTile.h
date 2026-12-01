/*--------------------------------------------------------------------------*/
/*--------------------------- File SlidingTile.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template SlidingTile, which implements the
 * Domain concept [see Domain.h] for the sliding-tile puzzles with the
 * Manhattan distance heuristic, and for the class Word128, the unsigned
 * integer of 128 bits in which the boards of more than 16 cells are
 * packed. The puzzle with \f$ W H - 1 \f$ tiles is played on a board of
 * \f$ W \times H \f$ cells.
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

#ifndef __PBeFS_SlidingTile
 #define __PBeFS_SlidingTile
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>

#include <bit>

#include <cstddef>

#include <cstdint>

#include <cstdlib>

#include <limits>

#include <ostream>

#include <sstream>

#include <stdexcept>

#include <string>

#include <type_traits>

#include <utility>

#include <vector>

#include "PBeFS/astar/Domain.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS Word128 ------------------------------*/
/*--------------------------------------------------------------------------*/
/// an unsigned integer of 128 bits, as two words of 64
/** It has the operations on bits that a packed board needs (and, or,
 * exclusive or, not, the shifts and the count of the trailing zeros),
 * written on two words so
 * that they are the same with every compiler, none of which has to offer an
 * integer of 128 bits; it is trivially copyable, and two of them are equal
 * if their words are. */

struct Word128 {

 std::uint64_t lo = 0;                           ///< the bits 0 to 63
 std::uint64_t hi = 0;                           ///< the bits 64 to 127

 constexpr Word128( void ) noexcept = default;

 /// the integer of value l

 constexpr Word128( std::uint64_t l ) noexcept : lo( l ) {}

 /// the integer of the words l and h

 constexpr Word128( std::uint64_t l , std::uint64_t h ) noexcept
  : lo( l ) , hi( h ) {}

 /// the bits 0 to 63

 explicit constexpr operator std::uint64_t( void ) const noexcept {
  return( lo );
  }

 friend constexpr bool operator==( const Word128 & a , const Word128 & b )
  noexcept = default;

 friend constexpr Word128 operator&( Word128 a , Word128 b ) noexcept {
  return( Word128( a.lo & b.lo , a.hi & b.hi ) );
  }

 friend constexpr Word128 operator|( Word128 a , Word128 b ) noexcept {
  return( Word128( a.lo | b.lo , a.hi | b.hi ) );
  }

 friend constexpr Word128 operator^( Word128 a , Word128 b ) noexcept {
  return( Word128( a.lo ^ b.lo , a.hi ^ b.hi ) );
  }

 friend constexpr Word128 operator~( Word128 a ) noexcept {
  return( Word128( ~a.lo , ~a.hi ) );
  }

 /// the shift to the left by n bits, \f$ 0 \leq n < 128 \f$

 friend constexpr Word128 operator<<( Word128 a , int n ) noexcept {
  if( n == 0 )
   return( a );
  if( n >= 64 )
   return( Word128( 0 , a.lo << ( n - 64 ) ) );
  return( Word128( a.lo << n , ( a.hi << n ) | ( a.lo >> ( 64 - n ) ) ) );
  }

 /// the shift to the right by n bits, \f$ 0 \leq n < 128 \f$

 friend constexpr Word128 operator>>( Word128 a , int n ) noexcept {
  if( n == 0 )
   return( a );
  if( n >= 64 )
   return( Word128( a.hi >> ( n - 64 ) , 0 ) );
  return( Word128( ( a.lo >> n ) | ( a.hi << ( 64 - n ) ) , a.hi >> n ) );
  }

 Word128 & operator|=( Word128 b ) noexcept { return( *this = *this | b ); }

 /// the number of trailing zero bits, 128 if a is 0

 [[nodiscard]] friend constexpr int countr_zero( Word128 a ) noexcept {
  return( a.lo ? std::countr_zero( a.lo ) : 64 + std::countr_zero( a.hi ) );
  }

 };  // end( struct( Word128 ) )

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/// the regions of the board of a hand-made feature projection of
/// SlidingTile [see SlidingTile::tile_abstraction()]

enum class TileRegions {
 single ,  ///< each cell by itself, i.e., Zobrist hashing
 pair ,    ///< the cells 2 k and 2 k + 1, in the order of the rows
 line ,    ///< the rows
 block ,   ///< the blocks of 2 x 2 cells
 half ,    ///< the first W H / 2 cells and the others
 quad ,    ///< four blocks of 6 cells, the center ignored (5 x 5)
 cross ,   ///< five regions of 5 cells around the center (5 x 5)
 odd       ///< the middle column and four regions of 5 cells (5 x 5)
 };

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS SlidingTile ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the sliding-tile puzzle on a board of at most 25 cells
/** The board has \f$ W \times H \f$ cells, with \f$ W H \leq 25 \f$. A
 * state is packed into one integer, the field of \f$ b \f$ bits of the cell
 * \f$ i = r W + k \f$ holding the tile in row \f$ r \f$ and column \f$ k \f$
 * (0 being the blank): a word of 64 bits with \f$ b = 4 \f$ up to 16
 * cells, as for the 15-puzzle, and a Word128 with \f$ b = 5 \f$ above, as
 * for the 24-puzzle. The integer is at the same time the state, its
 * equality test and the key of its hash, as advocated by Burns et al.
 * (SoCS 2012). The blank is found as the zero field of the integer with a
 * few bitwise operations, and the Manhattan distance is updated
 * incrementally from a table of the change caused by each move of each
 * tile. The puzzle is a BidirectionalDomain: since a move is undone by the
 * opposite one, the predecessors of a board are its successors, and the
 * backward heuristic is the Manhattan distance from the start, from a
 * second table.
 *
 * The feature i of Zobrist hashing is "tile t is in cell c", with
 * \f$ i = t W H + c \f$, for the tiles \f$ t = 1 , \ldots , W H - 1 \f$. The
 * abstract feature of Abstract Zobrist hashing keeps of the cell only
 * whether it lies in the upper or in the lower half of the board, which is
 * the hand-crafted projection of Jinnai and Fukunaga (JAIR 2017, fig. 8b)
 * for the 15-puzzle. The state abstraction of AHDA* looks at the cells of
 * tiles 1, 2 and 3, and the nblocks of PBNF at those of the blank and of
 * tiles 1 and 2 [see Burns et al., JAIR 2010]. The perfect hash, the rank
 * of the permutation, is one word up to 20 cells and two words above, since
 * 21! exceeds \f$ 2^{64} \f$, and perfect_unhash() inverts it; with the
 * unit moves undone by the opposite ones and the bipartite graph of the
 * boards, this is what SortedDDDAStar needs. For the greedy and the
 * width-based searches the puzzle has a second heuristic, the misplaced
 * tiles, prefers the moves that lower the Manhattan distance, and its goal
 * features are the tiles in their goal cells; for EPEA* it generates the
 * successors of a given \f$ \Delta f \f$ [see PartialExpansionDomain]. */

template< int W , int H >
class SlidingTile {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 static constexpr int width = W;           ///< the number of columns
 static constexpr int height = H;          ///< the number of rows
 static constexpr int cells = W * H;       ///< the number of cells

 static_assert( ( W >= 2 ) && ( H >= 2 ) && ( cells <= 25 ) ,
                "SlidingTile: the packed state holds at most 25 cells" );

 static constexpr int bits = cells <= 16 ? 4 : 5;  ///< the bits of a cell

 using state_type = std::conditional_t< cells <= 16 , std::uint64_t ,
                                        Word128 >;  ///< a packed board
 using cost_type = int;                    ///< the cost type
 using board_type = std::array< std::uint8_t , cells >;  ///< a board
 using rank_type = std::conditional_t< cells <= 20 , std::uint64_t ,
                                       Word128 >;  ///< a perfect hash

 /// the moves cost 1 and are undone by the opposite ones
 static constexpr bool unit_undirected = true;
 /// the blank changes the colour of its cell, on a chessboard, at each
 /// move, so that every cycle of moves is even
 static constexpr bool bipartite = true;

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// the goal of Korf (1985): the blank in the first cell, then 1 , 2 , ...

 [[nodiscard]] static board_type korf_goal( void ) {
  board_type b{};
  for( int i = 0 ; i < cells ; ++i )
   b[ i ] = static_cast< std::uint8_t >( i );
  return( b );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// constructor, taking the start and the goal boards
 /** Constructs the puzzle of going from \p start to \p goal; throws
  * std::invalid_argument if either is not a permutation of 0 , ... ,
  * W H - 1, or if the goal cannot be reached from the start. */

 explicit SlidingTile( const board_type & start ,
                       const board_type & goal = korf_goal() )
  : f_start( pack( check( start ) ) ) , f_goal( pack( check( goal ) ) ) {
  if( parity( start ) != parity( goal ) )
   throw( std::invalid_argument( "SlidingTile::SlidingTile: the goal is "
                                 "not reachable from the start" ) );
  int start_cell[ cells ] = {};
  for( int c = 0 ; c < cells ; ++c ) {
   v_goal_cell[ goal[ c ] ] = c;
   start_cell[ start[ c ] ] = c;
   }
  for( int t = 1 ; t < cells ; ++t )
   for( int c = 0 ; c < cells ; ++c ) {
    v_md[ t ][ c ] = distance( c , v_goal_cell[ t ] );
    v_ms[ t ][ c ] = distance( c , start_cell[ t ] );
    }
  for( int b = 0 ; b < cells ; ++b ) {
   const int r = b / W , k = b % W;
   Moves & o = v_moves[ b ];
   if( r > 0 )
    o.cell[ o.n++ ] = b - W;
   if( k > 0 )
    o.cell[ o.n++ ] = b - 1;
   if( k < W - 1 )
    o.cell[ o.n++ ] = b + 1;
   if( r < H - 1 )
    o.cell[ o.n++ ] = b + W;
   }
  }

/*------------------------- METHODS OF THE DOMAIN --------------------------*/
 /// the start board

 [[nodiscard]] state_type initial_state( void ) const noexcept {
  return( f_start );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// true if s is the goal board

 [[nodiscard]] bool is_goal( state_type s ) const noexcept {
  return( s == f_goal );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the hash of a board: its packed integer, mixed

 [[nodiscard]] std::uint64_t hash( state_type s ) const noexcept {
  if constexpr( cells <= 16 )
   return( ADS::splitmix64( s ) );
  else
   return( ADS::splitmix64( s.lo ^ ADS::splitmix64( s.hi ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the Manhattan distance of s from the goal

 [[nodiscard]] cost_type heuristic( state_type s ) const noexcept {
  int h = 0;
  for( int c = 0 ; c < cells ; ++c )
   h += v_md[ tile( s , c ) ][ c ];
  return( h );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// calls f( t , 1 , h( t ) ) for each successor t of s
 /** Calls \p f( t , 1 , h( t ) ) for each successor t of \p s, h( t ) being
  * computed from \p h = h( s ) by the change of the moved tile. */

 template< class F >
 void for_each_successor( state_type s , cost_type h , F && f ) const {
  moves( s , h , no_op , v_md , [ & ]( state_type t , int ht , int ) {
   f( t , 1 , ht );
   } );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the moves to the goal estimated by the Manhattan distance, which is the
 /// heuristic, every move costing 1 [see DistanceDomain]

 [[nodiscard]] cost_type distance( state_type s ) const noexcept {
  return( heuristic( s ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// calls f( t , 1 ) for each predecessor t of s, which are its successors,
 /// the moves being reversible at the same cost [see PredecessorDomain]

 template< class F >
 void for_each_predecessor( state_type s , F && f ) const {
  for_each_successor( s , cost_type( 0 ) ,
                      [ & ]( state_type t , cost_type c , cost_type ) {
                       f( t , c );
                       } );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// as above, but without the successor that op, the cell where the blank
 /// was, leads back to; the operator of a successor is the cell of the
 /// blank in s

 template< class F >
 void for_each_successor( state_type s , cost_type h , std::uint8_t op ,
                          F && f ) const {
  moves( s , h , op , v_md , [ & ]( state_type t , int ht , int b ) {
   f( t , 1 , ht , std::uint8_t( b ) );
   } );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the board that op, the cell where the blank was, turned into s: the
 /// tile now in op goes back to the blank of s [see ReversibleDomain]

 [[nodiscard]] static state_type predecessor( state_type s ,
                                              std::uint8_t op ) noexcept {
  const int b = blank( s );
  const int t = tile( s , op );
  return( ( s & ~( state_type( c_tile ) << ( bits * op ) ) )
          | ( state_type( t ) << ( bits * b ) ) );
  }

/*--------------------- METHODS OF THE BACKWARD SEARCH ---------------------*/
 /// the goal board

 [[nodiscard]] state_type goal_state( void ) const noexcept {
  return( f_goal );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the Manhattan distance of s from the start, the heuristic of the
 /// backward search

 [[nodiscard]] cost_type backward_heuristic( state_type s ) const noexcept {
  int h = 0;
  for( int c = 0 ; c < cells ; ++c )
   h += v_ms[ tile( s , c ) ][ c ];
  return( h );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// calls f( t , 1 , hb( t ) ) for each predecessor t of s, which are its
 /// successors, since a move is undone by the opposite move

 template< class F >
 void for_each_predecessor( state_type s , cost_type h , F && f ) const {
  moves( s , h , no_op , v_ms , [ & ]( state_type t , int ht , int ) {
   f( t , 1 , ht );
   } );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// as above, without the predecessor that op leads back to

 template< class F >
 void for_each_predecessor( state_type s , cost_type h , std::uint8_t op ,
                            F && f ) const {
  moves( s , h , op , v_ms , [ & ]( state_type t , int ht , int b ) {
   f( t , 1 , ht , std::uint8_t( b ) );
   } );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the cost of every move, the least cost of an edge

 [[nodiscard]] static constexpr cost_type min_edge_cost( void ) noexcept {
  return( 1 );
  }

/*---------------------- FEATURES FOR ZOBRIST HASHING ----------------------*/
 /// the number of features: one per pair ( tile , cell )

 [[nodiscard]] static constexpr std::size_t num_features( void ) noexcept {
  return( std::size_t( cells ) * cells );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// calls f( t W H + c ) for each tile t != 0 in each cell c of s

 template< class F >
 void for_each_feature( state_type s , F && f ) const {
  for( int c = 0 ; c < cells ; ++c )
   if( const int t = tile( s , c ) )
    f( std::size_t( t * cells + c ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// calls f( k W H + c ) and f( k W H + b ) for the tile k that the move
 /// from s to its successor t slides from the cell c to the cell b of the
 /// blank of s
 /** The fields of \f$ s \oplus t \f$ hold k in the cells b and c and 0
  * elsewhere, so that the two cells are found without the blanks. */

 template< class F >
 void for_each_feature_change( state_type s , state_type t , F && f ) const {
  const state_type d = s ^ t;
  if( d == state_type( 0 ) )
   return;
  using std::countr_zero;
  const int i = countr_zero( d ) / bits;
  const int k = tile( d , i );
  const int j =
   countr_zero( d & ~( state_type( c_tile ) << ( bits * i ) ) ) / bits;
  f( std::size_t( k * cells + i ) );
  f( std::size_t( k * cells + j ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the number of feature groups: one per tile, the blank included

 [[nodiscard]] static constexpr std::size_t num_feature_groups( void )
  noexcept {
  return( std::size_t( cells ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the group of a feature: its tile, whose cells exclude each other

 [[nodiscard]] static constexpr std::size_t feature_group( std::size_t i )
  noexcept {
  return( i / cells );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// calls f( t W H + c , t W H + b ) for each tile t and cells c and b next
 /// to each other: the move of t from c to b, one ground operator for each
 /// pair, the blank having no feature

 template< class F >
 void for_each_feature_transition( F && f ) const {
  for( int t = 1 ; t < cells ; ++t )
   for( int c = 0 ; c < cells ; ++c )
    for( int i = 0 ; i < v_moves[ c ].n ; ++i )
     f( std::size_t( t * cells + c ) ,
        std::size_t( t * cells + v_moves[ c ].cell[ i ] ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the number of abstract features: one per pair ( tile , half board )

 [[nodiscard]] static constexpr std::size_t num_abstract_features( void )
  noexcept {
  return( std::size_t( cells ) * 2 );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the abstract feature of a feature: the tile and the half of its cell

 [[nodiscard]] static constexpr std::size_t abstract_feature( std::size_t i )
  noexcept {
  const std::size_t t = i / cells , c = i % cells;
  return( t * 2 + ( c / W >= H / 2 ? 1 : 0 ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// a hand-made feature projection: the abstract feature of each feature
 /** The abstract feature of "tile t in cell c" is the pair of t and of the
  * region of c, for the tiles t in \\p tiles (all if empty) and the regions
  * of \\p r, and no_abstract_feature for the other tiles; the returned
  * table, by feature, is that of FeatureAbstraction::of() [see
  * Distribution.h]. Ignoring all the tiles but a few gives the AHDA* of
  * Burns et al. (JAIR 2010) as Zobrist hashing of the abstract state; the
  * regions are those of the work distributions compared by Jinnai and
  * Fukunaga (AAAI 2016, JAIR 2017), and quad, cross and odd are for the
  * board 5 x 5 only. Throws std::invalid_argument for a region that the
  * board has not, or a tile out of [ 1 , W H ). */

 [[nodiscard]] static std::vector< std::uint32_t > tile_abstraction(
  TileRegions r , const std::vector< int > & tiles = {} ) {
  int reg[ cells ];
  for( int c = 0 ; c < cells ; ++c )
   reg[ c ] = region( r , c );
  bool keep[ cells ] = {};
  for( int t : tiles ) {
   if( ( t < 1 ) || ( t >= cells ) )
    throw( std::invalid_argument( "SlidingTile::tile_abstraction: no tile "
                                  + std::to_string( t ) ) );
   keep[ t ] = true;
   }
  std::vector< std::uint32_t > a( num_features() , no_abstract_feature );
  for( int t = 1 ; t < cells ; ++t )
   if( tiles.empty() || keep[ t ] )
    for( int c = 0 ; c < cells ; ++c )
     if( reg[ c ] >= 0 )
      a[ std::size_t( t * cells + c ) ] = std::uint32_t( t * cells +
                                                         reg[ c ] );
  return( a );
  }

/*--------------------------- STATE ABSTRACTIONS ---------------------------*/
 /// the abstract state of AHDA*: the cells of tiles 1, 2 and 3

 [[nodiscard]] std::uint64_t abstract_state( state_type s ) const noexcept {
  int p[ 4 ] = { 0 , 0 , 0 , 0 };
  for( int c = 0 ; c < cells ; ++c )
   if( const int t = tile( s , c ) ; ( t >= 1 ) && ( t <= 3 ) )
    p[ t ] = c;
  return( ( std::uint64_t( p[ 1 ] ) * cells + p[ 2 ] ) * cells + p[ 3 ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the number of nblocks: one per triple of cells, not all of them used

 [[nodiscard]] static constexpr std::size_t num_nblocks( void ) noexcept {
  return( std::size_t( cells ) * cells * cells );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the nblock of PBNF: the cells of the blank and of tiles 1 and 2

 [[nodiscard]] std::size_t nblock( state_type s ) const noexcept {
  int p[ 3 ] = { 0 , 0 , 0 };
  for( int c = 0 ; c < cells ; ++c )
   if( const int t = tile( s , c ) ; t <= 2 )
    p[ t ] = c;
  return( nblock_id( p[ 0 ] , p[ 1 ] , p[ 2 ] ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// calls f( b' ) for each abstract successor b' of the nblock b

 template< class F >
 void for_each_nblock_successor( std::size_t b , F && f ) const {
  const int p2 = int( b % cells );
  const int p1 = int( b / cells % cells );
  const int p0 = int( b / cells / cells );
  if( ( p0 == p1 ) || ( p0 == p2 ) || ( p1 == p2 ) )
   return;                                    // not an abstract state
  const Moves & o = v_moves[ p0 ];
  for( int i = 0 ; i < o.n ; ++i ) {
   const int c = o.cell[ i ];
   if( c == p1 )
    f( nblock_id( c , p0 , p2 ) );
   else
    if( c == p2 )
     f( nblock_id( c , p1 , p0 ) );
    else
     f( nblock_id( c , p1 , p2 ) );
   }
  }

/*---------------------- OTHER HEURISTICS AND HASHES -----------------------*/
 /// the heuristic of PA*SE: the sum of the displacements of the tiles

 [[nodiscard]] cost_type pairwise_heuristic( state_type s , state_type t )
  const noexcept {
  int ps[ cells ] , pt[ cells ];
  for( int c = 0 ; c < cells ; ++c ) {
   ps[ tile( s , c ) ] = c;
   pt[ tile( t , c ) ] = c;
   }
  int h = 0;
  for( int k = 1 ; k < cells ; ++k )
   h += distance( ps[ k ] , pt[ k ] );
  return( h );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the lexicographic rank of the permutation of the cells of the tiles
 /** It is the perfect hash of Korf and Schultze (2005), by which Burns et
  * al. (JAIR 2010) distributed the states of HDA*: as Jinnai and Fukunaga
  * (JAIR 2017) show, modulo the number of processors it depends on very
  * few tiles, and it is kept as a poor work distribution to compare to. */

 [[nodiscard]] std::uint64_t perfect_hash( state_type s ) const noexcept
  requires( cells <= 20 ) {
  return( rank_of( s ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the same rank above 20 cells, on two words, below \f$ 25! < 2^{84}
 /// \f$ for the 24-puzzle; it does not make the puzzle a
 /// PerfectHashDomain, whose hash is one word

 [[nodiscard]] Word128 perfect_hash( state_type s ) const noexcept
  requires( cells > 20 ) {
  return( rank_of( s ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the board of rank r, the inverse of perfect_hash()

 [[nodiscard]] static state_type perfect_unhash( rank_type r ) noexcept {
  int digit[ cells ];
  for( int k = cells - 1 ; k >= 0 ; --k )
   digit[ k ] = int( div_mod( r , std::uint32_t( cells - k ) ) );
  state_type s = 0;
  std::uint32_t used = 0;
  for( int k = 0 ; k < cells ; ++k ) {
   int c = 0;                                     // the digit[ k ]-th free
   for( int free = digit[ k ] ; ; ++c )           // cell
    if( ! ( used & ( 1u << c ) ) && ( free-- == 0 ) )
     break;
   used |= 1u << c;
   s = s | ( state_type( std::uint64_t( k ) ) << ( bits * c ) );
   }
  return( s );
  }

/*----------------- FOR THE GREEDY AND THE WIDTH SEARCHES ------------------*/
 /// two heuristics: the Manhattan distance and the misplaced tiles

 [[nodiscard]] static constexpr std::size_t num_heuristics( void ) noexcept
 {
  return( 2 );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the heuristic i of s: the Manhattan distance for i = 0, the number of
 /// misplaced tiles for i = 1 [see MultiHeuristicDomain]

 [[nodiscard]] cost_type heuristic( state_type s , std::size_t i ) const
  noexcept {
  if( i == 0 )
   return( heuristic( s ) );
  int h = 0;
  for( int c = 0 ; c < cells ; ++c )
   h += v_md[ tile( s , c ) ][ c ] ? 1 : 0;
  return( h );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the preferred successors of s: those whose moved tile gets closer to
 /// its goal cell, i.e., the moves that lower the Manhattan distance [see
 /// PreferredDomain]

 [[nodiscard]] auto preferences( state_type s ) const noexcept {
  return( [ this , s , b = blank( s ) ]( state_type t ) {
   const int c = blank( t );
   const int k = tile( s , c );
   return( v_md[ k ][ b ] < v_md[ k ][ c ] );
   } );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// calls f( i ) for each feature of the goal, tile t in its goal cell
 /// [see GoalFeatureDomain]

 template< class F >
 void for_each_goal_feature( F && f ) const {
  for( int t = 1 ; t < cells ; ++t )
   f( std::size_t( t * cells + v_goal_cell[ t ] ) );
  }

/*------------------------- FOR PARTIAL EXPANSION --------------------------*/
 /// the successors of s, but the one that op leads back to, whose
 /// \f$ \Delta f \f$ is delta, returning the least larger one of the
 /// others [see PartialExpansionDomain]
 /** A move costs 1 and changes the Manhattan distance by 1 or -1, so that
  * \f$ \Delta f \in \{ 0 , 2 \} \f$, read from the table of the
  * distances without building the successor. */

 template< class F >
 cost_type for_each_successor_delta( state_type s , cost_type h ,
                                     std::uint8_t op , cost_type delta ,
                                     F && f ) const {
  const int b = blank( s );
  const Moves & o = v_moves[ b ];
  cost_type next = std::numeric_limits< cost_type >::max();
  for( int i = 0 ; i < o.n ; ++i ) {
   const int c = o.cell[ i ];
   if( c == op )
    continue;
   const int t = tile( s , c );
   const cost_type dh = v_md[ t ][ b ] - v_md[ t ][ c ];
   const cost_type df = 1 + dh;
   if( df == delta ) {
    const state_type child = ( s & ~( state_type( c_tile ) << ( bits * c ) ) )
                             | ( state_type( t ) << ( bits * b ) );
    f( child , 1 , h + dh , std::uint8_t( b ) );
    }
   else
    if( ( df > delta ) && ( df < next ) )
     next = df;
   }
  return( next );
  }

/*----------------------------- BOARD HELPERS ------------------------------*/
 /// the tile in the cell c of s

 [[nodiscard]] static int tile( state_type s , int c ) noexcept {
  return( int( std::uint64_t( s >> ( bits * c ) ) & c_tile ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the cell of the blank in s, i.e., of the zero field of the integer
 /** The bits of each field are or-ed into its lowest one, which is then 0
  * only in the field of the blank. */

 [[nodiscard]] static int blank( state_type s ) noexcept {
  state_type t = s;
  for( int k = 1 ; k < bits ; ++k )
   t |= s >> k;
  t = ~t & c_low_bits;
  using std::countr_zero;
  return( countr_zero( t ) / bits );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// packs a board into a word

 [[nodiscard]] static state_type pack( const board_type & b ) noexcept {
  state_type s = 0;
  for( int c = 0 ; c < cells ; ++c )
   s |= state_type( b[ c ] ) << ( bits * c );
  return( s );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// unpacks a word into a board

 [[nodiscard]] static board_type unpack( state_type s ) noexcept {
  board_type b{};
  for( int c = 0 ; c < cells ; ++c )
   b[ c ] = static_cast< std::uint8_t >( tile( s , c ) );
  return( b );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// reads a board: W H numbers, the tiles cell by cell, 0 for the blank

 [[nodiscard]] static board_type parse( const std::string & text ) {
  std::istringstream in( text );
  board_type b{};
  for( int c = 0 ; c < cells ; ++c ) {
   int t = -1;
   if( ! ( in >> t ) || ( t < 0 ) || ( t >= cells ) )
    throw( std::invalid_argument( "SlidingTile::parse: bad board" ) );
   b[ c ] = static_cast< std::uint8_t >( t );
   }
  return( check( b ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// reads an instance given by the cells of the tiles
 /** The format of the instances of Burns et al. (JAIR 2010): the height
  * and the width, the words "starting positions for each tile:", the cell
  * of each tile from the blank (the tile 0) on, the words "goal
  * positions:" and the goal cell of each tile; the cells are counted row
  * by row. Returns the start and the goal boards, and throws
  * std::invalid_argument if the size is not H by W or the cells are not a
  * permutation. */

 [[nodiscard]] static std::pair< board_type , board_type > read_positions(
                                                      std::istream & in ) {
  int h = 0 , w = 0;
  if( ! ( in >> h >> w ) || ( h != H ) || ( w != W ) )
   throw( std::invalid_argument( "SlidingTile::read_positions: not a "
                                 "board of this size" ) );
  board_type b[ 2 ];
  for( int k = 0 ; k < 2 ; ++k ) {
   std::string word;
   while( ( in >> word ) && ( word.back() != ':' ) ) {}
   std::uint32_t seen = 0;
   for( int t = 0 ; t < cells ; ++t ) {
    int c = -1;
    if( ! ( in >> c ) || ( c < 0 ) || ( c >= cells ) ||
        ( ( seen >> c ) & 1u ) )
     throw( std::invalid_argument( "SlidingTile::read_positions: bad "
                                   "cells" ) );
    seen |= 1u << c;
    b[ k ][ c ] = static_cast< std::uint8_t >( t );
    }
   }
  return( std::pair( b[ 0 ] , b[ 1 ] ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// prints a board, one row per line

 static void print( std::ostream & os , state_type s ) {
  for( int r = 0 ; r < H ; ++r ) {
   for( int k = 0 ; k < W ; ++k ) {
    const int t = tile( s , r * W + k );
    if( t == 0 )
     os << "   ";
    else
     os << ( t < 10 ? "  " : " " ) << t;
    }
   os << '\n';
   }
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 /// the cells adjacent to a cell, in the order up, left, right, down
 struct Moves {
  int n = 0;
  int cell[ 4 ] = { 0 , 0 , 0 , 0 };
  };

 // the rank of the permutation of the cells of the tiles of s, in mixed
 // radix: the digit of tile k is its cell among those still free
 [[nodiscard]] static rank_type rank_of( state_type s ) noexcept {
  int pos[ cells ];
  for( int c = 0 ; c < cells ; ++c )
   pos[ tile( s , c ) ] = c;
  rank_type r( 0 );
  std::uint32_t used = 0;
  for( int k = 0 ; k < cells ; ++k ) {
   const std::uint32_t below = used & ( ( 1u << pos[ k ] ) - 1u );
   r = mul_add( r , std::uint32_t( cells - k ) ,
                std::uint32_t( pos[ k ] - std::popcount( below ) ) );
   used |= 1u << pos[ k ];
   }
  return( r );
  }

 // r m + a, and r / m with r set to the quotient and the remainder
 // returned, for m and a below 2^32, on one word and on two
 [[nodiscard]] static std::uint64_t mul_add( std::uint64_t r ,
                                             std::uint32_t m ,
                                             std::uint32_t a ) noexcept {
  return( r * m + a );
  }

 [[nodiscard]] static Word128 mul_add( Word128 r , std::uint32_t m ,
                                       std::uint32_t a ) noexcept {
  const std::uint64_t p0 = ( r.lo & 0xFFFFFFFFu ) * m + a;
  const std::uint64_t p1 = ( r.lo >> 32 ) * m + ( p0 >> 32 );
  return( Word128( ( p0 & 0xFFFFFFFFu ) | ( p1 << 32 ) ,
                   r.hi * m + ( p1 >> 32 ) ) );
  }

 static std::uint64_t div_mod( std::uint64_t & r , std::uint32_t m )
  noexcept {
  const std::uint64_t q = r / m;
  const std::uint64_t rem = r - q * m;
  r = q;
  return( rem );
  }

 static std::uint64_t div_mod( Word128 & r , std::uint32_t m ) noexcept {
  std::uint64_t rem = 0;
  std::uint64_t limb[ 4 ] = { r.hi >> 32 , r.hi & 0xFFFFFFFFu ,
                              r.lo >> 32 , r.lo & 0xFFFFFFFFu };
  for( auto & x : limb ) {
   const std::uint64_t cur = ( rem << 32 ) | x;
   x = cur / m;
   rem = cur % m;
   }
  r = Word128( ( limb[ 2 ] << 32 ) | limb[ 3 ] ,
               ( limb[ 0 ] << 32 ) | limb[ 1 ] );
  return( rem );
  }

 /// the bits of the field of a cell
 static constexpr std::uint64_t c_tile = ( std::uint64_t( 1 ) << bits ) - 1;

 /// the lowest bit of the field of each cell
 static constexpr state_type c_low_bits = [] {
  state_type m = 0;
  for( int c = 0 ; c < cells ; ++c )
   m = m | ( state_type( 1 ) << ( bits * c ) );
  return( m );
  }();

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // calls f( t , h( t ) , b ) for each board t one move away from s but the
 // one with the blank in the cell op, b being the cell of the blank in s
 // and h( t ) computed from h = h( s ) by the distances md

 template< class F >
 void moves( state_type s , int h , std::uint8_t op ,
             const int ( &md )[ cells ][ cells ] , F && f ) const {
  const int b = blank( s );
  const Moves & o = v_moves[ b ];
  for( int i = 0 ; i < o.n ; ++i ) {
   const int c = o.cell[ i ];
   if( c == op )
    continue;
   const int t = tile( s , c );
   const state_type child = ( s & ~( state_type( c_tile ) << ( bits * c ) ) )
                            | ( state_type( t ) << ( bits * b ) );
   f( child , h + md[ t ][ b ] - md[ t ][ c ] , b );
   }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the Manhattan distance between two cells

 static int distance( int a , int b ) noexcept {
  return( std::abs( a / W - b / W ) + std::abs( a % W - b % W ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the region of the cell c in r, -1 if r ignores c; throws if the board
 // has not the regions of r

 static int region( TileRegions r , int c ) {
  const int row = c / W , col = c % W;
  // the regions of the board 5 x 5 by cell, the center ignored in quad
  static constexpr int quad[ 25 ] = { 0 , 0 , 0 , 1 , 1 , 0 , 0 , 0 , 1 , 1 ,
                                      2 , 2 , -1 , 1 , 1 , 2 , 2 , 3 , 3 , 3 ,
                                      2 , 2 , 3 , 3 , 3 };
  static constexpr int cross[ 25 ] = { 0 , 0 , 3 , 3 , 3 , 0 , 0 , 4 , 3 ,
                                       3 , 0 , 4 , 4 , 4 , 2 , 1 , 1 , 4 , 2 ,
                                       2 , 1 , 1 , 1 , 2 , 2 };
  static constexpr int odd[ 25 ] = { 0 , 0 , 4 , 2 , 2 , 0 , 0 , 4 , 2 , 2 ,
                                     0 , 1 , 4 , 2 , 3 , 1 , 1 , 4 , 3 , 3 ,
                                     1 , 1 , 4 , 3 , 3 };
  switch( r ) {
   case( TileRegions::single ): return( c );
   case( TileRegions::pair ): return( c / 2 );
   case( TileRegions::line ): return( row );
   case( TileRegions::block ): return( row / 2 * ( ( W + 1 ) / 2 ) +
                                       col / 2 );
   case( TileRegions::half ): return( c < cells / 2 ? 0 : 1 );
   default: break;
   }
  if( ( W != 5 ) || ( H != 5 ) )
   throw( std::invalid_argument( "SlidingTile::tile_abstraction: regions "
                                 "of the board 5 x 5 only" ) );
  if( r == TileRegions::quad )
   return( quad[ c ] );
  if( r == TileRegions::cross )
   return( cross[ c ] );
  return( odd[ c ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the index of the nblock with the blank in p0 and tiles 1 , 2 in p1 , p2

 static std::size_t nblock_id( int p0 , int p1 , int p2 ) noexcept {
  return( ( std::size_t( p0 ) * cells + p1 ) * cells + p2 );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // throws unless b is a permutation of 0 , ... , cells - 1

 static const board_type & check( const board_type & b ) {
  std::uint32_t seen = 0;
  for( std::uint8_t t : b ) {
   if( ( t >= cells ) || ( ( seen >> t ) & 1u ) )
    throw( std::invalid_argument( "SlidingTile::check: not a permutation" )
           );
   seen |= 1u << t;
   }
  return( b );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the invariant of solvability: the parity of the permutation of the tiles
 // plus, on boards of even width, the row of the blank

 static int parity( const board_type & b ) noexcept {
  int inv = 0 , blank_row = 0;
  for( int i = 0 ; i < cells ; ++i ) {
   if( b[ i ] == 0 ) {
    blank_row = i / W;
    continue;
    }
   for( int j = i + 1 ; j < cells ; ++j )
    if( b[ j ] && ( b[ j ] < b[ i ] ) )
     ++inv;
   }
  return( ( W % 2 == 1 ? inv : inv + blank_row ) % 2 );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 state_type f_start;                             ///< the start board
 state_type f_goal;                              ///< the goal board
 int v_goal_cell[ cells ] = {};                  ///< the goal cell of a tile
 int v_md[ cells ][ cells ] = {};    ///< distance of tile t in c from goal
 int v_ms[ cells ][ cells ] = {};   ///< distance of tile t in c from start
 Moves v_moves[ cells ];                    ///< the cells next to each cell

 };  // end( class( SlidingTile ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

using EightPuzzle = SlidingTile< 3 , 3 >;       ///< the 8-puzzle
using FifteenPuzzle = SlidingTile< 4 , 4 >;     ///< the 15-puzzle
using TwentyFourPuzzle = SlidingTile< 5 , 5 >;  ///< the 24-puzzle

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_SlidingTile */

/*--------------------------------------------------------------------------*/
/*------------------------- End File SlidingTile.h -------------------------*/
/*--------------------------------------------------------------------------*/
