/*--------------------------------------------------------------------------*/
/*------------------------ File PermutationPDB.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the pattern databases of the permutation puzzles: the
 * concept PermutationDomain, the abstract space PermutationSpace of a
 * pattern, the class template PermutationPDB of its table, built by
 * abstract_distances() [see AbstractionPDB.h], PermutationHeuristic, the
 * maximum or the sum of several of them, each possibly looked up also at
 * the conjugates of the state by symmetries of the puzzle
 * [see PermutationLookup], PDBDomain, any Domain with such a heuristic in
 * place of (or besides) its own, and RelativePDBDomain, the same with
 * tables that store the distances modulo 3.
 *
 * A permutation puzzle has groups of positions, each holding as many
 * objects as positions; an object of a group with modulus m also has an
 * orientation in \f$ [ 0 , m ) \f$. A move is, for each group, a
 * permutation of the positions and a turn per position: the object that
 * comes to the position i is the one that was at \f$ \mathrm{from}[ i ]
 * \f$, and its orientation grows by \f$ \mathrm{turn}[ i ] \f$ modulo m.
 * The pancakes, the burned pancakes (m = 2), TopSpin and the corners
 * (m = 3) and edges (m = 2) of Rubik's cube are such puzzles; the
 * sliding-tile puzzles are not, since a move depends on where the blank
 * is, and keep their own tables [see PatternDatabase.h].
 *
 * A pattern is a set of k objects of a group, all the others being "don't
 * care" as in Culberson and Schaeffer (1998): its abstract state is the
 * sequence of the positions of the k objects, a k-permutation of the n
 * positions, with their k orientations, and its rank is
 *
 * \f[
 *   \mathrm{rank}( p , o ) = \mathrm{rank}_R( p ) \, m^{k'} +
 *   \sum_{j < k'} o_j m^j ,
 * \f]
 *
 * \f$ \mathrm{rank}_R \f$ being a Ranking [see Permutation.h] and
 * \f$ k' = k \f$, or \f$ k - 1 \f$ when the pattern holds the whole group
 * and the orientations of a group sum to 0 modulo m in every state, the
 * last one being then implied (the \f$ 8! \cdot 3^7 \f$ states of the
 * corners of Korf, 1997). A move is an edge of the abstract space from the
 * image of a state to the image of its successor, of the cost of the move,
 * or a loop when it moves no object of the pattern; the abstract
 * predecessor of \f$ ( p , o ) \f$ by a move has the object j at
 * \f$ \mathrm{from}[ p_j ] \f$ with the orientation
 * \f$ o_j - \mathrm{turn}[ p_j ] \f$. The distance of the image of a state
 * is thus at most the cost of any of its paths, and the maximum of the
 * tables of several patterns is admissible and consistent; their sum is
 * admissible when no move moves objects of two patterns (which an additive
 * PermutationHeuristic checks), which holds for no puzzle of this header
 * but holds for the Towers of Hanoi [see TowersOfHanoi.h], whose moves
 * move one disk.
 *
 * A table stores the distances in 4 or 8 bits each, or the least distance
 * of each group of C consecutive ranks, which keeps the maximum admissible
 * but not consistent, or the distances modulo 3 [see AbstractionTable and
 * Mod3Table]. The residues need every move of cost 1 with its inverse
 * among the moves, so that the distances of two neighbors of the abstract
 * space differ by at most one; then the value of each table at a
 * successor follows from its value at the parent and the residue of the
 * successor, but the value of the maximum of several tables does not,
 * since the table that gives the maximum may change: RelativePDBDomain
 * keeps the value of each table in the state, one byte per table, and a
 * search with it expands the same nodes as with the tables of the
 * distances themselves:
 *
 * \code{.unparsed}
 *  1  function SUCCESSOR-VALUES(v, t)    ▷ v_j: the table j at the parent
 *  2     for each table j do
 *  3        x ← res_j(ψ_j(t))             ▷ ψ_j: the abstraction of j
 *  4        w_j ← v_j + ((x − v_j + 1) mod 3) − 1
 *  5     return w, max_j w_j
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

#ifndef __PBeFS_PermutationPDB
 #define __PBeFS_PermutationPDB
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <array>

#include <concepts>

#include <cstddef>

#include <cstdint>

#include <cstdio>

#include <stdexcept>

#include <string>

#include <utility>

#include <vector>

#include "PBeFS/astar/AbstractionPDB.h"

#include "PBeFS/astar/Domain.h"

#include "PBeFS/astar/Permutation.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/// a group of the positions of a permutation puzzle

//! [heuristics-sig-permutation-types]
struct PermutationGroup {
 unsigned size = 0;         ///< the positions, and the objects
 unsigned modulus = 1;      ///< the orientations of an object (1: none)
 bool zero_sum = false;     ///< the orientations sum to 0 modulo modulus
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a move of a permutation puzzle, by group

struct PermutationMove {
 /// from[ g ][ i ]: the position whose object comes to i
 std::vector< std::vector< std::uint8_t > > from;
 /// turn[ g ][ i ]: what its orientation grows by
 std::vector< std::vector< std::uint8_t > > turn;
 unsigned cost = 1;         ///< the cost, 1 to 254
 };
//! [heuristics-sig-permutation-types]

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a lookup of a PermutationHeuristic: the table of index table at the
/// conjugate \f$ S^{-1} s S \f$ of the state s by a symmetry S, given as a
/// move whose cost is not used (no group: the identity)

struct PermutationLookup {
 std::size_t table = 0;     ///< the index of the table
 PermutationMove symmetry;  ///< the symmetry S
 };

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONCEPTS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// a callable accepting a permutation, used only to state the concepts
 struct permutation_sink {
  void operator()( const std::uint8_t * , const std::uint8_t * ) const
   noexcept {}
  };

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/// a Domain that is a permutation puzzle
/** permutation_groups() and permutation_moves() describe the puzzle [see
 * the file header], every move of the Domain being one of the moves;
 * permutation_of( s , g , obj , ori ) writes in obj[ i ] and ori[ i ] the
 * object at the position i of the group g in the state s and its
 * orientation, and for_each_goal_permutation( g , f ) calls f( obj , ori )
 * for the group g of each goal (of several, if the goals are more). */

//! [heuristics-sig-permutation-domain]
template< class D >
concept PermutationDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s , unsigned g ,
           std::uint8_t * o , std::uint8_t * r ) {
  { d.permutation_groups() }
   -> std::convertible_to< std::vector< PermutationGroup > >;
  { d.permutation_moves() }
   -> std::convertible_to< std::vector< PermutationMove > >;
  d.permutation_of( s , g , o , r );
  d.for_each_goal_permutation( g , detail::permutation_sink{} );
  };
//! [heuristics-sig-permutation-domain]

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS PermutationSpace -------------------------*/
/*--------------------------------------------------------------------------*/
/// the abstract space of a pattern of a permutation puzzle
/** An AbstractSpace [see AbstractionPDB.h]: the states are the ranks of
 * the positions and orientations of the objects of the pattern [see the
 * file header], the goals the images of the goals of the puzzle, and the
 * edges the moves that move an object of the pattern. */

template< Ranking R = LexRanking >
class PermutationSpace {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// the space of the objects of the group g of a puzzle, with its goals
 /** goals holds, for each goal, the n objects and the n orientations of
  * the group g, by position. Throws std::invalid_argument if g, a move,
  * the objects or the goals do not fit the groups, or if the number of
  * the abstract states does not fit 64 bits. */

 PermutationSpace( const std::vector< PermutationGroup > & groups ,
                   const std::vector< PermutationMove > & moves , unsigned g ,
                   const std::vector< std::uint8_t > & objects ,
                   const std::vector< std::pair< std::vector< std::uint8_t > ,
                                                 std::vector< std::uint8_t >
                                                 > > & goals )
  : f_group( check_group( groups , g ) ) , f_objects( objects ) ,
    f_rank( f_group.size , unsigned( objects.size() ) ) {
  const unsigned n = f_group.size , k = unsigned( objects.size() );
  std::vector< bool > seen( n , false );
  for( std::uint8_t x : objects ) {
   if( ( x >= n ) || seen[ x ] )
    throw( std::invalid_argument( "PermutationSpace: bad objects" ) );
   seen[ x ] = true;
   }
  if( k == 0 )
   throw( std::invalid_argument( "PermutationSpace: no object" ) );
  f_digits = ( ( k == n ) && f_group.zero_sum ) ? k - 1 : k;
  f_size = f_rank.size();
  for( unsigned j = 0 ; j < f_digits ; ++j ) {
   if( f_size > ~std::uint64_t( 0 ) / f_group.modulus )
    throw( std::invalid_argument( "PermutationSpace: more than 2^64 "
                                  "states" ) );
   f_size *= f_group.modulus;
   }
  for( const PermutationMove & m : moves ) {
   if( ( m.from.size() <= g ) || ( m.from[ g ].size() != n ) ||
       ( ( m.turn.size() > g ) && ! m.turn[ g ].empty() &&
         ( m.turn[ g ].size() != n ) ) || ( m.cost == 0 ) ||
       ( m.cost > 254 ) )
    throw( std::invalid_argument( "PermutationSpace: bad move" ) );
   Step st;
   st.cost = m.cost;
   st.from = m.from[ g ];
   st.turn = ( m.turn.size() > g ) && ! m.turn[ g ].empty()
             ? m.turn[ g ] : std::vector< std::uint8_t >( n , 0 );
   v_steps.push_back( std::move( st ) );
   }
  for( const auto & [ obj , ori ] : goals ) {
   if( ( obj.size() != n ) || ( ori.size() != n ) )
    throw( std::invalid_argument( "PermutationSpace: bad goal" ) );
   std::vector< std::uint8_t > loc( n ) , o( n );
   for( unsigned i = 0 ; i < n ; ++i ) {
    loc[ obj[ i ] ] = std::uint8_t( i );
    o[ obj[ i ] ] = ori[ i ];
    }
   v_goals.push_back( rank_objects( loc.data() , o.data() ) );
   }
  }

/*---------------------- METHODS FOR READING THE DATA ----------------------*/
 /// the number of the abstract states

 [[nodiscard]] std::uint64_t size( void ) const noexcept { return( f_size ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the objects of the pattern

 [[nodiscard]] const std::vector< std::uint8_t > & objects( void ) const
  noexcept {
  return( f_objects );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the group of the pattern

 [[nodiscard]] const PermutationGroup & group( void ) const noexcept {
  return( f_group );
  }

/*-------------------------------- RANKING ---------------------------------*/
 /// the rank of the abstract state whose object j is at p[ j ] with the
 /// orientation o[ j ], j indexing the objects of the pattern

 [[nodiscard]] std::uint64_t rank( const std::uint8_t * p ,
                                   const std::uint8_t * o ) const noexcept {
  std::uint64_t r = f_rank.rank( p );
  for( unsigned j = f_digits ; j-- > 0 ; )
   r = r * f_group.modulus + o[ j ];
  return( r );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the rank of the image of a state, loc[ x ] and ori[ x ] being the
 /// position and the orientation of each object x of the group

 [[nodiscard]] std::uint64_t rank_objects( const std::uint8_t * loc ,
                                           const std::uint8_t * ori ) const
  noexcept {
  std::uint8_t p[ 256 ] , o[ 256 ];
  for( std::size_t j = 0 ; j < f_objects.size() ; ++j ) {
   p[ j ] = loc[ f_objects[ j ] ];
   o[ j ] = ori[ f_objects[ j ] ];
   }
  return( rank( p , o ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// writes in p and o the abstract state of rank r

 void unrank( std::uint64_t r , std::uint8_t * p , std::uint8_t * o ) const
  noexcept {
  unsigned sum = 0;
  for( unsigned j = 0 ; j < f_digits ; ++j ) {
   o[ j ] = std::uint8_t( r % f_group.modulus );
   sum += o[ j ];
   r /= f_group.modulus;
   }
  if( f_digits < f_objects.size() )
   o[ f_digits ] = std::uint8_t( ( f_group.modulus - sum % f_group.modulus )
                                 % f_group.modulus );
  f_rank.unrank( r , p );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// true if every move costs 1 and has its inverse among the moves, on the
 /// group of the pattern: the edge \f$ ( r' , r ) \f$ of the abstract space
 /// then comes with the edge \f$ ( r , r' ) \f$, both of cost 1, as the
 /// residues of a Mod3Table need

 [[nodiscard]] bool reversible( void ) const noexcept {
  const unsigned n = f_group.size , m = f_group.modulus;
  for( const Step & a : v_steps ) {
   if( a.cost != 1 )
    return( false );
   bool inverse = false;
   for( const Step & b : v_steps ) {        // a then b is the identity
    bool id = true;
    for( unsigned i = 0 ; id && ( i < n ) ; ++i )
     id = ( a.from[ b.from[ i ] ] == i ) &&
          ( ( a.turn[ b.from[ i ] ] + b.turn[ i ] ) % m == 0 );
    if( id ) {
     inverse = true;
     break;
     }
    }
   if( ! inverse )
    return( false );
   }
  return( true );
  }

/*---------------------------- THE ABSTRACT SPACE --------------------------*/
 /// calls f( r ) for each abstract goal

 template< class F >
 void for_each_goal( F && f ) const {
  for( std::uint64_t g : v_goals )
   f( g );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// calls f( r' , c ) for each predecessor r' of r by a move of cost c
 /// that moves an object of the pattern

 template< class F >
 void for_each_predecessor( std::uint64_t r , F && f ) const {
  const std::size_t k = f_objects.size();
  const unsigned m = f_group.modulus;
  std::uint8_t p[ 256 ] , o[ 256 ] , q[ 256 ] , u[ 256 ];
  unrank( r , p , o );
  for( const Step & st : v_steps ) {
   bool moved = false;
   for( std::size_t j = 0 ; j < k ; ++j ) {
    q[ j ] = st.from[ p[ j ] ];
    u[ j ] = std::uint8_t( ( o[ j ] + m - st.turn[ p[ j ] ] % m ) % m );
    moved = moved || ( q[ j ] != p[ j ] ) || ( u[ j ] != o[ j ] );
    }
   if( moved )
    f( rank( q , u ) , st.cost );
   }
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 /// a move restricted to the group
 struct Step {
  std::vector< std::uint8_t > from;
  std::vector< std::uint8_t > turn;
  unsigned cost = 1;
  };

 // the group g, checked
 [[nodiscard]] static PermutationGroup check_group(
  const std::vector< PermutationGroup > & groups , unsigned g ) {
  if( ( g >= groups.size() ) || ( groups[ g ].size == 0 ) ||
      ( groups[ g ].size > 256 ) || ( groups[ g ].modulus == 0 ) ||
      ( groups[ g ].modulus > 256 ) )
   throw( std::invalid_argument( "PermutationSpace: bad group" ) );
  return( groups[ g ] );
  }

 PermutationGroup f_group;                      ///< the group
 std::vector< std::uint8_t > f_objects;         ///< the pattern
 R f_rank;                                      ///< the ranking
 unsigned f_digits = 0;                         ///< orientations ranked
 std::uint64_t f_size = 0;                      ///< the abstract states
 std::vector< Step > v_steps;                   ///< the moves
 std::vector< std::uint64_t > v_goals;          ///< the abstract goals

 };  // end( class( PermutationSpace ) )

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS PermutationPDB --------------------------*/
/*--------------------------------------------------------------------------*/
/// the pattern database of a pattern of a permutation puzzle
/** The table of a PermutationSpace, stored by T: AbstractionTable< B >
 * (the default, B bits per entry), AbstractionTable< B , C > (the least
 * distance of each group of C consecutive ranks) or Mod3Table (the
 * distances modulo 3, which needs a reversible space [see
 * PermutationSpace::reversible()]). It is built on threads workers of
 * Executor and, with a cache directory, saved there under a name and a
 * key that depend on the puzzle, the goals, the pattern, the ranking and
 * T, and loaded back the next time. */

template< Ranking R = LexRanking , unsigned B = 8 ,
          class T = AbstractionTable< B > >
class PermutationPDB {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 using table_type = T;                           ///< the table

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// the database of the objects of the group g of the Domain d
 /** Throws std::invalid_argument if T is relative and the space is not
  * reversible. */

 template< PermutationDomain D ,
           ADS::WorkerExecutor Executor = ADS::ThreadPool >
 PermutationPDB( const D & d , unsigned g ,
                 const std::vector< std::uint8_t > & objects ,
                 unsigned threads = 0 , const std::string & cache = "" ,
                 Executor * = nullptr )
  : f_group( g ) , f_space( d.permutation_groups() , d.permutation_moves() ,
                            g , objects , goals_of( d , g ) ) {
  if constexpr( T::relative )
   if( ! f_space.reversible() )
    throw( std::invalid_argument( "PermutationPDB: the residues need moves "
                                  "of cost 1, each with its inverse" ) );
  const std::uint64_t key = key_of( d , g , objects );
  char hex[ 17 ];
  std::snprintf( hex , sizeof( hex ) , "%016llx" ,
                 static_cast< unsigned long long >( key ) );
  f_table = T::cached( cache , std::string( "perm-" ) + R::name + "-" +
                       T::tag() + "-" + hex + ".pdb" , key , f_space.size() ,
                       [ & ] {
                        return( abstract_distances< Executor >( f_space ,
                                                                threads ) );
                        } );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the database of p, whose table has one rank per entry, stored by T
 /** Throws std::invalid_argument if T is relative and the space is not
  * reversible, or if an entry of p is saturated (\f$ 2^{B'} - 1 \f$ with
  * \f$ B' = 4 \f$), since its residue would be wrong. */

 template< unsigned B2 >
 explicit PermutationPDB( const PermutationPDB< R , B2 > & p )
  : f_group( p.group() ) , f_space( p.space() ) {
  if constexpr( T::relative )
   if( ! f_space.reversible() )
    throw( std::invalid_argument( "PermutationPDB: the residues need moves "
                                  "of cost 1, each with its inverse" ) );
  f_table = T( p.table().size() , [ & ]( std::uint64_t r ) {
   const unsigned v = p.table()[ r ];
   if( T::relative && ( B2 == 4 ) && ( v == 15 ) )
    throw( std::invalid_argument( "PermutationPDB: a saturated entry has no "
                                  "residue" ) );
   return( v );
   } );
  }

/*-------------------------------- LOOKUPS ---------------------------------*/
 /// the value of the image of a state whose objects x of the group are at
 /// loc[ x ] with the orientations ori[ x ]; with a relative T, by the
 /// descent of relative_value()

 [[nodiscard]] unsigned value( const std::uint8_t * loc ,
                               const std::uint8_t * ori ) const {
  if constexpr( T::relative )
   return( relative_value( f_space , f_table ,
                           f_space.rank_objects( loc , ori ) ) );
  else
   return( f_table[ f_space.rank_objects( loc , ori ) ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the residue of the value of the image of a state [see value()]

 [[nodiscard]] unsigned residue( const std::uint8_t * loc ,
                                 const std::uint8_t * ori ) const noexcept
  requires( T::relative ) {
  return( f_table.residue( f_space.rank_objects( loc , ori ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the value of the image of the state s of the Domain d

 template< PermutationDomain D >
 [[nodiscard]] unsigned value( const D & d ,
                               const typename D::state_type & s ) const {
  std::uint8_t obj[ 256 ] , ori[ 256 ] , loc[ 256 ] , o[ 256 ];
  d.permutation_of( s , f_group , obj , ori );
  for( unsigned i = 0 ; i < f_space.group().size ; ++i ) {
   loc[ obj[ i ] ] = std::uint8_t( i );
   o[ obj[ i ] ] = ori[ i ];
   }
  return( value( loc , o ) );
  }

/*---------------------- METHODS FOR READING THE DATA ----------------------*/
 /// the group of the pattern

 [[nodiscard]] unsigned group( void ) const noexcept { return( f_group ); }

 /// the abstract space

 [[nodiscard]] const PermutationSpace< R > & space( void ) const noexcept {
  return( f_space );
  }

 /// the table

 [[nodiscard]] const T & table( void ) const noexcept { return( f_table ); }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 // the goals of the group g of d
 template< PermutationDomain D >
 [[nodiscard]] static std::vector< std::pair< std::vector< std::uint8_t > ,
                                              std::vector< std::uint8_t > > >
  goals_of( const D & d , unsigned g ) {
  const auto groups = d.permutation_groups();
  if( g >= groups.size() )
   throw( std::invalid_argument( "PermutationPDB: bad group" ) );
  const unsigned n = groups[ g ].size;
  std::vector< std::pair< std::vector< std::uint8_t > ,
                          std::vector< std::uint8_t > > > v;
  d.for_each_goal_permutation( g , [ & ]( const std::uint8_t * o ,
                                          const std::uint8_t * r ) {
   v.emplace_back( std::vector< std::uint8_t >( o , o + n ) ,
                   std::vector< std::uint8_t >( r , r + n ) );
   } );
  return( v );
  }

 // the key of the table: a checksum of the puzzle, the goals, the pattern,
 // the ranking and T
 template< PermutationDomain D >
 [[nodiscard]] static std::uint64_t key_of( const D & d , unsigned g ,
                                            const std::vector< std::uint8_t >
                                            & objects ) {
  std::vector< std::uint8_t > b;
  const auto add = [ & ]( std::uint64_t x ) {
   for( int i = 0 ; i < 8 ; ++i )
    b.push_back( std::uint8_t( x >> ( 8 * i ) ) );
   };
  for( const PermutationGroup & gr : d.permutation_groups() ) {
   add( gr.size );
   add( gr.modulus );
   add( gr.zero_sum );
   }
  for( const PermutationMove & m : d.permutation_moves() ) {
   add( m.cost );
   if( m.from.size() > g )
    b.insert( b.end() , m.from[ g ].begin() , m.from[ g ].end() );
   if( m.turn.size() > g )
    b.insert( b.end() , m.turn[ g ].begin() , m.turn[ g ].end() );
   }
  for( const auto & [ o , r ] : goals_of( d , g ) ) {
   b.insert( b.end() , o.begin() , o.end() );
   b.insert( b.end() , r.begin() , r.end() );
   }
  add( g );
  add( objects.size() );
  b.insert( b.end() , objects.begin() , objects.end() );
  for( const char * c = R::name ; *c ; ++c )
   b.push_back( std::uint8_t( *c ) );
  for( std::uint64_t w : T::key_words() )
   add( w );
  return( detail::table_checksum( b.data() , b.size() ) );
  }

 unsigned f_group;                              ///< the group
 PermutationSpace< R > f_space;                 ///< the abstract space
 T f_table;                                     ///< the table

 };  // end( class( PermutationPDB ) )

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS PermutationHeuristic -----------------------*/
/*--------------------------------------------------------------------------*/
/// the maximum, or the sum, of pattern databases of a permutation puzzle
/** The state is read once per group, and each table is looked up. The sum
 * is admissible only if no move moves objects of two patterns [see the
 * file header], since each table counts the cost of every move that moves
 * an object of its pattern; an additive heuristic checks it on the moves of
 * the Domain, whatever the positions of the objects: the patterns of its
 * tables are disjoint, and no move changes the objects of two groups that
 * hold a pattern, or two positions of a group that holds two patterns. With
 * a relative T the
 * value of a state is found by a descent in each table, and
 * RelativePDBDomain finds that of a successor from the values of its
 * parent, table by table, by values() and next().
 *
 * The lookups may also be given [see PermutationLookup]: each is a table
 * at the conjugate \f$ S^{-1} s S \f$ of the state s by a symmetry S of
 * the puzzle, i.e., a permutation and turns of the positions such that
 * \f$ S^{-1} M S \f$ is a move of the cost of M for every move M, and
 * \f$ S^{-1} g S \f$ a goal for every goal g, products being taken as
 * those of the moves (s then M is the successor of s by M). Conjugation by
 * S is then a bijection of the moves and of the goals, and an automorphism
 * of the state space: the conjugate of a successor of s by M is the
 * successor of the conjugate of s by \f$ S^{-1} M S \f$, and the distance
 * to the goals is the same at s and at its conjugate. Each lookup is thus
 * the table of a pattern of the puzzle (that of the objects which S maps
 * onto the pattern of the table), and the maximum of the lookups is
 * admissible and consistent; with a relative T a lookup changes by at most
 * one along a move, as a table does, and its residue gives its value
 * [see relative_step()]. The values, those of values() and next() and
 * those that combine() takes, are those of the lookups, in their order. */

template< PermutationDomain D , Ranking R = LexRanking , unsigned B = 8 ,
          class T = AbstractionTable< B > >
class PermutationHeuristic {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 using PDB = PermutationPDB< R , B , T >;          ///< a table

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// the heuristic of the tables pdbs of the Domain d (which must outlive
 /// it), their maximum or, if additive, their sum
 /** Throws std::invalid_argument if the heuristic is additive and the
  * tables may not be summed [see the class]. */

 PermutationHeuristic( const D & d , std::vector< PDB > pdbs ,
                       bool additive = false )
  : PermutationHeuristic( d , std::move( pdbs ) , {} , additive ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the heuristic of the lookups of the tables pdbs of the Domain d (each
 /// table once, at the state itself, if lookups is empty)
 /** Throws std::invalid_argument if a lookup names no table, if its
  * symmetry does not fit the groups or is not a symmetry of the puzzle
  * [see the class], or if the heuristic is additive and a table is looked
  * up twice or at a conjugate, or the tables may not be summed (their
  * patterns not disjoint, or a move that may move objects of two of them;
  * see the class). */

 PermutationHeuristic( const D & d , std::vector< PDB > pdbs ,
                       std::vector< PermutationLookup > lookups ,
                       bool additive = false )
  : f_d( d ) , v_pdbs( std::move( pdbs ) ) , f_additive( additive ) ,
    f_groups( unsigned( d.permutation_groups().size() ) ) {
  if( lookups.empty() )
   for( std::size_t j = 0 ; j < v_pdbs.size() ; ++j )
    lookups.push_back( PermutationLookup{ j , {} } );
  set_lookups( std::move( lookups ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the heuristic of the tables of h, each stored by T [see the
 /// conversion of PermutationPDB], with the lookups of h; throws
 /// std::invalid_argument as the constructor above

 template< unsigned B2 >
 explicit PermutationHeuristic( const PermutationHeuristic< D , R , B2 > & h )
  : f_d( h.domain() ) , f_additive( h.additive() ) ,
    f_groups( unsigned( h.domain().permutation_groups().size() ) ) {
  v_pdbs.reserve( h.pdbs().size() );
  for( const auto & p : h.pdbs() )
   v_pdbs.emplace_back( p );
  set_lookups( h.lookups() );
  }

/*-------------------------------- LOOKUPS ---------------------------------*/
 /// the value of the state s

 [[nodiscard]] unsigned operator()( const typename D::state_type & s ) const
 {
  unsigned v = 0;
  each( s , [ & ]( std::size_t , const PDB & p , const std::uint8_t * loc ,
                   const std::uint8_t * o ) {
   const unsigned x = p.value( loc , o );
   v = f_additive ? v + x : std::max( v , x );
   } );
  return( v );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// writes in v[ j ] the value of the lookup j for the state s

 void values( const typename D::state_type & s , std::uint8_t * v ) const {
  each( s , [ & ]( std::size_t j , const PDB & p , const std::uint8_t * loc ,
                   const std::uint8_t * o ) {
   v[ j ] = std::uint8_t( p.value( loc , o ) );
   } );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// writes in w[ j ] the value of the lookup j for the state t, a
 /// successor of a state whose values are v, from v[ j ] and the residue
 /// of t [see relative_step()]

 void next( const std::uint8_t * v , const typename D::state_type & t ,
            std::uint8_t * w ) const requires( T::relative ) {
  each( t , [ & ]( std::size_t j , const PDB & p , const std::uint8_t * loc ,
                   const std::uint8_t * o ) {
   w[ j ] = std::uint8_t( relative_step< T::modulus >( v[ j ] ,
                                                       p.residue( loc ,
                                                                  o ) ) );
   } );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the maximum, or the sum, of the values v of the lookups

 [[nodiscard]] unsigned combine( const std::uint8_t * v ) const noexcept {
  unsigned x = 0;
  for( std::size_t j = 0 ; j < v_lookups.size() ; ++j )
   x = f_additive ? x + v[ j ] : std::max< unsigned >( x , v[ j ] );
  return( x );
  }

/*---------------------- METHODS FOR READING THE DATA ----------------------*/
 /// the tables

 [[nodiscard]] const std::vector< PDB > & pdbs( void ) const noexcept {
  return( v_pdbs );
  }

 /// the lookups, as many as the values

 [[nodiscard]] const std::vector< PermutationLookup > & lookups( void )
  const noexcept {
  return( v_lookups );
  }

 /// the Domain

 [[nodiscard]] const D & domain( void ) const noexcept { return( f_d ); }

 /// true if the value is the sum of the tables

 [[nodiscard]] bool additive( void ) const noexcept { return( f_additive ); }

 /// the bytes of the entries of all the tables

 [[nodiscard]] std::size_t bytes( void ) const noexcept {
  std::size_t b = 0;
  for( const PDB & p : v_pdbs )
   b += p.table().bytes();
  return( b );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 /// a symmetry on one group: S and its inverse
 struct Conjugation {
  std::vector< std::uint8_t > from , turn;      ///< S
  std::vector< std::uint8_t > ifrom , iturn;    ///< its inverse
  };

 // the lookups l, checked, with the conjugation of each on the group of
 // its table (empty for the identity)
 void set_lookups( std::vector< PermutationLookup > l ) {
  const auto groups = f_d.permutation_groups();
  const auto moves = f_d.permutation_moves();
  std::vector< bool > used( v_pdbs.size() , false );
  for( const PermutationLookup & x : l ) {
   if( x.table >= v_pdbs.size() )
    throw( std::invalid_argument( "PermutationHeuristic: a lookup names no "
                                  "table" ) );
   if( f_additive && ( used[ x.table ] || ! x.symmetry.from.empty() ) )
    throw( std::invalid_argument( "PermutationHeuristic: the sum of a "
                                  "table looked up twice or at a conjugate"
                                  ) );
   used[ x.table ] = true;
   Conjugation c;
   if( ! x.symmetry.from.empty() ) {
    const auto full = conjugations( groups , x.symmetry );
    check_symmetry( groups , moves , full );
    c = full[ v_pdbs[ x.table ].group() ];
    }
   v_conj.push_back( std::move( c ) );
   }
  if( f_additive )
   check_additive( groups , moves , l );
  v_lookups = std::move( l );
  }

 // throws std::invalid_argument unless the tables of the lookups l may be
 // summed [see the class]: their patterns are disjoint, and no move may
 // move the objects of two of them whatever their positions, i.e., changes
 // (the position or the orientation of) the objects of two groups that hold
 // a pattern, or of two positions of a group that holds two patterns
 void check_additive( const std::vector< PermutationGroup > & groups ,
                      const std::vector< PermutationMove > & moves ,
                      const std::vector< PermutationLookup > & l ) const {
  std::vector< std::vector< bool > > in( groups.size() );
  std::vector< unsigned > held( groups.size() , 0 );
  for( const PermutationLookup & x : l ) {
   const PDB & p = v_pdbs[ x.table ];
   const unsigned g = p.group();
   in[ g ].resize( groups[ g ].size , false );
   for( std::uint8_t o : p.space().objects() ) {
    if( in[ g ][ o ] )
     throw( std::invalid_argument( "PermutationHeuristic: the sum of tables "
                                   "of patterns that are not disjoint" ) );
    in[ g ][ o ] = true;
    }
   ++held[ g ];
   }
  for( const PermutationMove & a : moves ) {
   unsigned touched = 0;
   bool shared = false;
   for( std::size_t g = 0 ; g < groups.size() ; ++g ) {
    if( held[ g ] == 0 )
     continue;
    const unsigned n = groups[ g ].size , m = groups[ g ].modulus;
    const bool turns = ( a.turn.size() > g ) && ! a.turn[ g ].empty();
    if( ( a.from.size() <= g ) || ( a.from[ g ].size() != n ) ||
        ( turns && ( a.turn[ g ].size() != n ) ) )
     throw( std::invalid_argument( "PermutationHeuristic: a move does not "
                                   "fit the groups" ) );
    unsigned moved = 0;
    for( unsigned i = 0 ; i < n ; ++i )
     moved += ( a.from[ g ][ i ] != i ) ||
              ( turns && ( a.turn[ g ][ i ] % m != 0 ) );
    touched += moved > 0;
    shared = shared || ( ( held[ g ] > 1 ) && ( moved > 1 ) );
    }
   if( shared || ( touched > 1 ) )
    throw( std::invalid_argument( "PermutationHeuristic: the sum of tables "
                                  "of patterns that a move may move "
                                  "together" ) );
   }
  }

 // the conjugation of the symmetry s on each group; throws
 // std::invalid_argument if it does not fit the groups
 [[nodiscard]] static std::vector< Conjugation > conjugations(
  const std::vector< PermutationGroup > & groups ,
  const PermutationMove & s ) {
  if( ( s.from.size() != groups.size() ) ||
      ( ! s.turn.empty() && ( s.turn.size() != groups.size() ) ) )
   throw( std::invalid_argument( "PermutationHeuristic: a symmetry does not "
                                 "fit the groups" ) );
  std::vector< Conjugation > v( groups.size() );
  for( std::size_t g = 0 ; g < groups.size() ; ++g ) {
   const unsigned n = groups[ g ].size , m = groups[ g ].modulus;
   Conjugation & c = v[ g ];
   c.from = s.from[ g ];
   c.turn = ( s.turn.size() > g ) && ! s.turn[ g ].empty()
            ? s.turn[ g ] : std::vector< std::uint8_t >( n , 0 );
   std::vector< bool > seen( n , false );
   bool ok = ( c.from.size() == n ) && ( c.turn.size() == n );
   for( unsigned i = 0 ; ok && ( i < n ) ; ++i ) {
    ok = ( c.from[ i ] < n ) && ! seen[ c.from[ i ] ] && ( c.turn[ i ] < m );
    if( ok )
     seen[ c.from[ i ] ] = true;
    }
   if( ! ok )
    throw( std::invalid_argument( "PermutationHeuristic: a symmetry does "
                                  "not fit the groups" ) );
   c.ifrom.assign( n , 0 );
   c.iturn.assign( n , 0 );
   for( unsigned i = 0 ; i < n ; ++i ) {
    c.ifrom[ c.from[ i ] ] = std::uint8_t( i );
    c.iturn[ c.from[ i ] ] = std::uint8_t( ( m - c.turn[ i ] ) % m );
    }
   }
  return( v );
  }

 // writes in f and t the conjugate \f$ S^{-1} x S \f$ of the element of
 // positions xf and turns xt on a group of n positions and modulus m
 static void conjugate( const Conjugation & c , unsigned n , unsigned m ,
                        const std::uint8_t * xf , const std::uint8_t * xt ,
                        std::uint8_t * f , std::uint8_t * t ) noexcept {
  for( unsigned i = 0 ; i < n ; ++i ) {
   const unsigned q = c.from[ i ] , y = xf[ q ];
   f[ i ] = c.ifrom[ y ];
   t[ i ] = std::uint8_t( ( c.iturn[ y ] + xt[ q ] + c.turn[ i ] ) % m );
   }
  }

 // throws std::invalid_argument unless conjugation by c maps every move to
 // a move of the same cost and every goal to a goal
 void check_symmetry( const std::vector< PermutationGroup > & groups ,
                      const std::vector< PermutationMove > & moves ,
                      const std::vector< Conjugation > & c ) const {
  const std::size_t ng = groups.size();
  const auto turns = [ & ]( const PermutationMove & x , std::size_t g ) {
   return( ( x.turn.size() > g ) && ! x.turn[ g ].empty()
           ? x.turn[ g ] : std::vector< std::uint8_t >( groups[ g ].size ,
                                                        0 ) );
   };
  for( const PermutationMove & a : moves ) {
   std::vector< std::vector< std::uint8_t > > f( ng ) , t( ng );
   for( std::size_t g = 0 ; g < ng ; ++g ) {
    const unsigned n = groups[ g ].size;
    const auto at = turns( a , g );
    f[ g ].assign( n , 0 );
    t[ g ].assign( n , 0 );
    conjugate( c[ g ] , n , groups[ g ].modulus , a.from[ g ].data() ,
               at.data() , f[ g ].data() , t[ g ].data() );
    }
   bool found = false;
   for( const PermutationMove & b : moves ) {
    bool same = b.cost == a.cost;
    for( std::size_t g = 0 ; same && ( g < ng ) ; ++g )
     same = ( b.from[ g ] == f[ g ] ) && ( turns( b , g ) == t[ g ] );
    if( same ) {
     found = true;
     break;
     }
    }
   if( ! found )
    throw( std::invalid_argument( "PermutationHeuristic: a symmetry maps a "
                                  "move to no move" ) );
   }
  for( std::size_t g = 0 ; g < ng ; ++g ) {
   const unsigned n = groups[ g ].size;
   std::vector< std::vector< std::uint8_t > > goals;
   f_d.for_each_goal_permutation( unsigned( g ) , [ & ](
    const std::uint8_t * o , const std::uint8_t * r ) {
    std::vector< std::uint8_t > x( o , o + n );
    x.insert( x.end() , r , r + n );
    goals.push_back( std::move( x ) );
    } );
   for( const auto & x : goals ) {
    std::vector< std::uint8_t > y( 2 * n );
    conjugate( c[ g ] , n , groups[ g ].modulus , x.data() , x.data() + n ,
               y.data() , y.data() + n );
    if( std::find( goals.begin() , goals.end() , y ) == goals.end() )
     throw( std::invalid_argument( "PermutationHeuristic: a symmetry maps "
                                   "a goal to no goal" ) );
    }
   }
  }

 // calls f( j , p , loc , o ) for each lookup j, of the table p, with the
 // place loc[ x ] and the orientation o[ x ] of each object x of its group
 // in s, or in the conjugate of s
 template< class F >
 void each( const typename D::state_type & s , F && f ) const {
  std::uint8_t obj[ 256 ] , ori[ 256 ] , loc[ 256 ] , o[ 256 ];
  std::uint8_t cf[ 256 ] , ct[ 256 ] , cl[ 256 ] , co[ 256 ];
  for( unsigned g = 0 ; g < f_groups ; ++g ) {
   bool read = false;
   for( std::size_t j = 0 ; j < v_lookups.size() ; ++j ) {
    const PDB & p = v_pdbs[ v_lookups[ j ].table ];
    if( p.group() != g )
     continue;
    const unsigned n = p.space().group().size;
    if( ! read ) {
     f_d.permutation_of( s , g , obj , ori );
     for( unsigned i = 0 ; i < n ; ++i ) {
      loc[ obj[ i ] ] = std::uint8_t( i );
      o[ obj[ i ] ] = ori[ i ];
      }
     read = true;
     }
    const Conjugation & c = v_conj[ j ];
    if( c.from.empty() ) {
     f( j , p , loc , o );
     continue;
     }
    conjugate( c , n , p.space().group().modulus , obj , ori , cf , ct );
    for( unsigned i = 0 ; i < n ; ++i ) {
     cl[ cf[ i ] ] = std::uint8_t( i );
     co[ cf[ i ] ] = ct[ i ];
     }
    f( j , p , cl , co );
    }
   }
  }

 const D & f_d;                                 ///< the Domain
 std::vector< PDB > v_pdbs;                     ///< the tables
 std::vector< PermutationLookup > v_lookups;    ///< the lookups
 std::vector< Conjugation > v_conj;             ///< their conjugations
 bool f_additive;                               ///< sum, not maximum
 unsigned f_groups;                             ///< the groups

 };  // end( class( PermutationHeuristic ) )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS PDBDomain -----------------------------*/
/*--------------------------------------------------------------------------*/
/// a Domain whose heuristic is the maximum of its own and of H
/** Everything is that of D, but the heuristic, \f$ \max( h_D( s ) , H( s )
 * ) \f$ for a callable H of the states (such as a PermutationHeuristic),
 * which is admissible and consistent if both are; the heuristic of each
 * successor is computed anew, that of D included. The edges, the perfect
 * hash and its inverse and the predecessors are those of D, so that the
 * PDBDomain of a Domain that SortedDDDAStar can search, or that is a
 * ReversibleDomain, is one too. */

template< Domain D , class H >
class PDBDomain {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using state_type = state_t< D >;                 ///< the state type
 using cost_type = cost_t< D >;                   ///< the cost type

 /// the code of D inlined in the searches, as D says [see flattens_search_v]
 static constexpr bool flatten_search = flattens_search_v< D >;

 /// every edge costs 1 and has its inverse if it is so in D
 static constexpr bool unit_undirected = detail::UnitUndirected< D >;
 /// every edge has its opposite of the same cost if it is so in D
 static constexpr bool undirected = detail::Undirected< D >;
 /// the graph is bipartite if it is so in D
 static constexpr bool bipartite = detail::Bipartite< D >;

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// constructor, taking the Domain and the heuristic (which must outlive
 /// the PDBDomain)

 PDBDomain( const D & d , const H & h ) : f_d( d ) , f_h( h ) {}

/*------------------------- METHODS OF THE DOMAIN --------------------------*/

 [[nodiscard]] state_type initial_state( void ) const {
  return( f_d.initial_state() );
  }

 [[nodiscard]] bool is_goal( const state_type & s ) const {
  return( f_d.is_goal( s ) );
  }

 [[nodiscard]] std::uint64_t hash( const state_type & s ) const {
  return( f_d.hash( s ) );
  }

 [[nodiscard]] cost_type heuristic( const state_type & s ) const {
  return( std::max( cost_type( f_d.heuristic( s ) ) ,
                    cost_type( f_h( s ) ) ) );
  }

 template< class F >
 void for_each_successor( const state_type & s , cost_type , F && f ) const
 {
  f_d.for_each_successor( s , f_d.heuristic( s ) ,
                          [ & ]( const state_type & t , cost_type c ,
                                 cost_type ht ) {
   f( t , c , std::max( ht , cost_type( f_h( t ) ) ) );
   } );
  }

 template< class F >
 void for_each_successor( const state_type & s , cost_type ,
                          std::uint8_t op , F && f ) const
  requires OperatorDomain< D > {
  f_d.for_each_successor( s , f_d.heuristic( s ) , op ,
                          [ & ]( const state_type & t , cost_type c ,
                                 cost_type ht , std::uint8_t o ) {
   f( t , c , std::max( ht , cost_type( f_h( t ) ) ) , o );
   } );
  }

 template< class F >
 void for_each_tree_successor( const state_type & s , cost_type ,
                               std::uint8_t op , F && f ) const
  requires TreeOperatorDomain< D > {
  f_d.for_each_tree_successor( s , f_d.heuristic( s ) , op ,
                               [ & ]( const state_type & t , cost_type c ,
                                      cost_type ht , std::uint8_t o ) {
   f( t , c , std::max( ht , cost_type( f_h( t ) ) ) , o );
   } );
  }

/*---------------------- FEATURES FOR ZOBRIST HASHING ----------------------*/

 [[nodiscard]] std::size_t num_features( void ) const
  requires FeatureDomain< D > {
  return( f_d.num_features() );
  }

 template< class F >
 void for_each_feature( const state_type & s , F && f ) const
  requires FeatureDomain< D > {
  f_d.for_each_feature( s , std::forward< F >( f ) );
  }

 template< class F >
 void for_each_feature_change( const state_type & s , const state_type & t ,
                               F && f ) const
  requires IncrementalFeatureDomain< D > {
  f_d.for_each_feature_change( s , t , std::forward< F >( f ) );
  }

/*------------------------------ OTHER HASHES ------------------------------*/

 [[nodiscard]] std::uint64_t perfect_hash( const state_type & s ) const
  requires PerfectHashDomain< D > {
  return( f_d.perfect_hash( s ) );
  }

 template< class R >
 [[nodiscard]] state_type perfect_unhash( const R & r ) const
  requires requires( const D & d ) { d.perfect_unhash( r ); } {
  return( f_d.perfect_unhash( r ) );
  }

/*------------------------------ PREDECESSORS ------------------------------*/

 [[nodiscard]] state_type predecessor( const state_type & s ,
                                       std::uint8_t op ) const
  requires ReversibleDomain< D > {
  return( f_d.predecessor( s , op ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the Domain

 [[nodiscard]] const D & domain( void ) const noexcept { return( f_d ); }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 const D & f_d;                                 ///< the Domain
 const H & f_h;                                 ///< the heuristic

 };  // end( class( PDBDomain ) )

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS RelativePDBDomain -------------------------*/
/*--------------------------------------------------------------------------*/
/// a state of a Domain with the values of the K tables of a heuristic

template< class S , unsigned K >
struct RelativeState {
 S state{};                               ///< the state of the Domain
 std::array< std::uint8_t , K > h{};      ///< the values of the tables

 /// equal if the states are (the values are those of the state)
 [[nodiscard]] bool operator==( const RelativeState & o ) const {
  return( state == o.state );
  }
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain whose heuristic is the maximum of its own and of H, H a
/// heuristic of relative tables
/** Everything is that of D, but the states, which are the RelativeState of
 * those of D with the value of each lookup of H, and the heuristic,
 * \f$ \max( h_D( s ) , H( s ) ) \f$. H, such as a PermutationHeuristic with
 * the tables of Mod3Table, has lookups(), whose size is that of the
 * values, values( s , v ), which writes in v[ j ] the value of its lookup
 * j for the state s, next( v , t , w ), which writes in w[ j ] the value
 * of the lookup j for t, a successor of a state whose values are v, and
 * combine( v ), the value of H from those of the lookups. The initial
 * state is the only one whose values are found by values(), i.e., by a
 * descent in each table [see relative_value()], and those of a successor
 * follow from its parent by next(), at the cost of one access per lookup
 * as with the tables of the distances themselves; thus, the heuristic is
 * that of H with the tables of the distances, and a search expands the
 * same nodes on both. The state is larger by K bytes, and the constructor
 * throws std::invalid_argument if H has more than K lookups; the values
 * are a function of the state, and two states are equal if those of D
 * are. */

template< Domain D , class H , unsigned K = 4 >
class RelativePDBDomain {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using inner_state = state_t< D >;                ///< a state of D
 using state_type = RelativeState< inner_state , K >;   ///< a state
 using cost_type = cost_t< D >;                   ///< the cost type

 /// the code of D inlined in the searches, as D says [see flattens_search_v]
 static constexpr bool flatten_search = flattens_search_v< D >;

 /// every edge has its opposite of the same cost if it is so in D
 static constexpr bool undirected = detail::Undirected< D >;

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// constructor, taking the Domain and the heuristic (which must outlive
 /// the RelativePDBDomain)

 RelativePDBDomain( const D & d , const H & h ) : f_d( d ) , f_h( h ) {
  if( h.lookups().size() > K )
   throw( std::invalid_argument( "RelativePDBDomain: more than K lookups" )
          );
  }

/*------------------------- METHODS OF THE DOMAIN --------------------------*/

 [[nodiscard]] state_type initial_state( void ) const {
  return( make( f_d.initial_state() ) );
  }

 [[nodiscard]] bool is_goal( const state_type & s ) const {
  return( f_d.is_goal( s.state ) );
  }

 [[nodiscard]] std::uint64_t hash( const state_type & s ) const {
  return( f_d.hash( s.state ) );
  }

 [[nodiscard]] cost_type heuristic( const state_type & s ) const {
  return( std::max( cost_type( f_d.heuristic( s.state ) ) ,
                    cost_type( f_h.combine( s.h.data() ) ) ) );
  }

 template< class F >
 void for_each_successor( const state_type & s , cost_type , F && f ) const
 {
  f_d.for_each_successor( s.state , f_d.heuristic( s.state ) ,
                          [ & ]( const inner_state & t , cost_type c ,
                                 cost_type ht ) {
   const state_type u = child( s , t );
   f( u , c , std::max( ht , cost_type( f_h.combine( u.h.data() ) ) ) );
   } );
  }

 template< class F >
 void for_each_successor( const state_type & s , cost_type ,
                          std::uint8_t op , F && f ) const
  requires OperatorDomain< D > {
  f_d.for_each_successor( s.state , f_d.heuristic( s.state ) , op ,
                          [ & ]( const inner_state & t , cost_type c ,
                                 cost_type ht , std::uint8_t o ) {
   const state_type u = child( s , t );
   f( u , c , std::max( ht , cost_type( f_h.combine( u.h.data() ) ) ) , o );
   } );
  }

 template< class F >
 void for_each_tree_successor( const state_type & s , cost_type ,
                               std::uint8_t op , F && f ) const
  requires TreeOperatorDomain< D > {
  f_d.for_each_tree_successor( s.state , f_d.heuristic( s.state ) , op ,
                               [ & ]( const inner_state & t , cost_type c ,
                                      cost_type ht , std::uint8_t o ) {
   const state_type u = child( s , t );
   f( u , c , std::max( ht , cost_type( f_h.combine( u.h.data() ) ) ) , o );
   } );
  }

/*---------------------- FEATURES FOR ZOBRIST HASHING ----------------------*/

 [[nodiscard]] std::size_t num_features( void ) const
  requires FeatureDomain< D > {
  return( f_d.num_features() );
  }

 template< class F >
 void for_each_feature( const state_type & s , F && f ) const
  requires FeatureDomain< D > {
  f_d.for_each_feature( s.state , std::forward< F >( f ) );
  }

 template< class F >
 void for_each_feature_change( const state_type & s , const state_type & t ,
                               F && f ) const
  requires IncrementalFeatureDomain< D > {
  f_d.for_each_feature_change( s.state , t.state , std::forward< F >( f ) );
  }

/*------------------------------ OTHER HASHES ------------------------------*/

 [[nodiscard]] std::uint64_t perfect_hash( const state_type & s ) const
  requires PerfectHashDomain< D > {
  return( f_d.perfect_hash( s.state ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the state s of D with the values of the tables, found by a descent in
 /// each of them

 [[nodiscard]] state_type make( const inner_state & s ) const {
  state_type u;
  u.state = s;
  f_h.values( s , u.h.data() );
  return( u );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the Domain

 [[nodiscard]] const D & domain( void ) const noexcept { return( f_d ); }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 // the successor t of s, with its values from those of s
 [[nodiscard]] state_type child( const state_type & s , const inner_state & t )
  const {
  state_type u;
  u.state = t;
  f_h.next( s.h.data() , t , u.h.data() );
  return( u );
  }

 const D & f_d;                                 ///< the Domain
 const H & f_h;                                 ///< the heuristic

 };  // end( class( RelativePDBDomain ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_PermutationPDB */

/*--------------------------------------------------------------------------*/
/*----------------------- End File PermutationPDB.h ------------------------*/
/*--------------------------------------------------------------------------*/
