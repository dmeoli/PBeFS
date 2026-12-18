/*--------------------------------------------------------------------------*/
/*--------------------------- File ObjectBlocks.h --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class ObjectBlocks, the exact canonical state of a
 * state of finite-domain variables under the exchange of interchangeable
 * objects, and for the struct ObjectBlock, which describes the objects of
 * one kind.
 *
 * A block holds \f$ k \f$ objects, each with a row of variables (the same
 * number of them for every object, with equal ranges position-wise), and
 * the reference variables of the block, whose values name its objects:
 * val[ o ] is the value that names the object o. The symmetric group
 * \f$ S_k \f$ of a block acts on a state by moving the row of o to the
 * place of the row of \f$ \pi( o ) \f$ and by renaming the value val[ o ]
 * of each reference variable as val[ \f$ \pi( o ) \f$ ]; the group H of
 * the blocks is the product of the groups of all of them. In the encoding
 * SAS+ of gripper, the variable of the position of a ball is the row of
 * the ball, and the variable of a gripper is both the row of the gripper
 * and a reference to the balls, whose values carry( ball, gripper ) name
 * them.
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

#ifndef __PBeFS_ObjectBlocks
 #define __PBeFS_ObjectBlocks
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <cstddef>

#include <numeric>

#include <span>

#include <stdexcept>

#include <string>

#include <utility>

#include <vector>

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
//! [object-blocks-sig]
/// a block of interchangeable objects [see ObjectBlocks]

struct ObjectBlock {

 /// the variables of each object: rows[ o ] those of the object o, all the
 /// rows of one width
 std::vector< std::vector< int > > rows;

 /// a variable whose values name the objects of the block
 struct Ref {
  int var;                       ///< the variable
  std::vector< int > val;        ///< val[ o ]: the value that names o
  };

 std::vector< Ref > refs;        ///< the reference variables of the block

 };  // end( struct( ObjectBlock ) )
//! [object-blocks-sig]

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS ObjectBlocks ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the exact canonical state under the group of some blocks of objects
/** The blocks must form a forest: each variable lies in at most one row,
 * each row holds at most one reference variable (in the same place of
 * every row of its block, with the same references), and the graph that
 * has an arc from a block to each block whose objects its rows reference is
 * acyclic. A state then points each object to at most one object of
 * another block, and each reference variable out of the rows (a free one)
 * to at most one object, and the canonical state is that of the tree
 * canonisation of Aho, Hopcroft and Ullman (1974): from the blocks that no
 * block references to those that reference no block, the signature of an
 * object is its row with the reference erased (the block referenced kept),
 * followed by the sorted pairs of the block and the signature of each
 * object that points to it and by the free variables that point to it;
 * then, from the blocks that reference no block back, the objects of each
 * block are sorted by their signature and by the new place of the object
 * they point to, the rows are moved to their new places and the values of
 * the reference variables renamed. The canonical state is a function of
 * the orbit of the state under the group H of the blocks, which makes it
 * exact: two states have the same canonical state if and only if one is
 * the image of the other under H. It costs
 * \f$ O( n + \sum_b k_b w_b \log k_b ) \f$ comparisons of signatures, with
 * n variables and the block b of \f$ k_b \f$ rows of \f$ w_b \f$
 * variables, the scratch vectors thread_local, hence canonical() is safe
 * from several threads at once. */

class ObjectBlocks {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// constructor, taking the range of each variable and the blocks; throws
 /// std::invalid_argument if a block has fewer than two objects, rows of
 /// different widths or ranges, a variable out of range or in two rows, a
 /// reference whose values are not distinct values of its variable, or if
 /// the blocks do not form a forest

 ObjectBlocks( std::vector< int > ranges ,
               std::vector< ObjectBlock > blocks )
  : v_range( std::move( ranges ) ) , v_blocks( std::move( blocks ) ) {
  const std::size_t n = v_range.size() , nb = v_blocks.size();
  const auto bad = []( const char * w ) {
   throw( std::invalid_argument( std::string( "ObjectBlocks: " ) + w ) );
   };
  const auto in = [ n ]( int v ) {
   return( ( v >= 0 ) && ( std::size_t( v ) < n ) );
   };

  // the objects and the rows
  v_base.assign( 1 , 0 );
  v_row_block.assign( n , -1 );
  v_row_obj.assign( n , -1 );
  v_row_pos.assign( n , -1 );
  for( std::size_t b = 0 ; b < nb ; ++b ) {
   const ObjectBlock & x = v_blocks[ b ];
   const std::size_t k = x.rows.empty() ?
                         ( x.refs.empty() ? 0 : x.refs[ 0 ].val.size() ) :
                         x.rows.size();
   if( k < 2 )
    bad( "a block has fewer than two objects" );
   for( std::size_t o = 0 ; o < x.rows.size() ; ++o ) {
    if( x.rows[ o ].size() != x.rows[ 0 ].size() )
     bad( "the rows of a block have different widths" );
    for( std::size_t j = 0 ; j < x.rows[ o ].size() ; ++j ) {
     const int v = x.rows[ o ][ j ];
     if( ! in( v ) || ( v_row_block[ std::size_t( v ) ] >= 0 ) )
      bad( "a variable of a row is out of range or in two rows" );
     if( v_range[ std::size_t( v ) ] !=
         v_range[ std::size_t( x.rows[ 0 ][ j ] ) ] )
      bad( "the rows of a block have different ranges" );
     v_row_block[ std::size_t( v ) ] = int( b );
     v_row_obj[ std::size_t( v ) ] = int( o );
     v_row_pos[ std::size_t( v ) ] = int( j );
     }
    }
   v_base.push_back( v_base.back() + k );
   }
  v_obj_block.resize( v_base.back() );
  for( std::size_t b = 0 ; b < nb ; ++b )
   for( std::size_t i = v_base[ b ] ; i < v_base[ b + 1 ] ; ++i )
    v_obj_block[ i ] = int( b );

  // the facts that name an object, and the reference of each
  v_fact_first.assign( 1 , 0 );
  for( std::size_t v = 0 ; v < n ; ++v ) {
   if( v_range[ v ] < 1 )
    bad( "a variable has no values" );
   v_fact_first.push_back( v_fact_first.back() +
                           std::size_t( v_range[ v ] ) );
   }
  v_name_obj.assign( v_fact_first.back() , -1 );
  v_name_ref.assign( v_fact_first.back() , -1 );
  std::vector< std::vector< int > > blocks_of( n );   // by variable
  for( std::size_t b = 0 ; b < nb ; ++b )
   for( std::size_t r = 0 ; r < v_blocks[ b ].refs.size() ; ++r ) {
    const ObjectBlock::Ref & x = v_blocks[ b ].refs[ r ];
    if( ! in( x.var ) || ( x.val.size() != size( b ) ) )
     bad( "a reference is out of range or names other objects" );
    const auto v = std::size_t( x.var );
    if( std::find( blocks_of[ v ].begin() , blocks_of[ v ].end() ,
                   int( b ) ) != blocks_of[ v ].end() )
     bad( "a variable is a reference of a block twice" );
    blocks_of[ v ].push_back( int( b ) );
    for( std::size_t o = 0 ; o < x.val.size() ; ++o ) {
     const int d = x.val[ o ];
     if( ( d < 0 ) || ( d >= v_range[ v ] ) ||
         ( v_name_obj[ v_fact_first[ v ] + std::size_t( d ) ] >= 0 ) )
      bad( "a value of a reference is out of range or names two "
           "objects" );
     v_name_obj[ v_fact_first[ v ] + std::size_t( d ) ] =
      int( v_base[ b ] + o );
     v_name_ref[ v_fact_first[ v ] + std::size_t( d ) ] = int( r );
     }
    if( ( v_row_block[ v ] < 0 ) && ( blocks_of[ v ].size() == 1 ) )
     v_free.push_back( int( v ) );
    }

  // the reference of the rows of each block: one place at most, with the
  // same references in every row
  const auto refs_of = [ & ]( std::size_t v ) {
   std::vector< std::pair< int , std::vector< int > > > s;
   for( const int b : blocks_of[ v ] )
    for( const auto & x : v_blocks[ std::size_t( b ) ].refs )
     if( std::size_t( x.var ) == v )
      s.emplace_back( b , x.val );
   std::sort( s.begin() , s.end() );
   return( s );
   };
  v_ref_pos.assign( nb , -1 );
  std::vector< std::vector< int > > arcs( nb );
  for( std::size_t b = 0 ; b < nb ; ++b ) {
   const auto & rows = v_blocks[ b ].rows;
   for( std::size_t j = 0 ; ! rows.empty() && ( j < rows[ 0 ].size() ) ;
        ++j ) {
    const auto first = refs_of( std::size_t( rows[ 0 ][ j ] ) );
    for( std::size_t o = 1 ; o < rows.size() ; ++o )
     if( refs_of( std::size_t( rows[ o ][ j ] ) ) != first )
      bad( "the rows of a block have different references" );
    if( first.empty() )
     continue;
    if( v_ref_pos[ b ] >= 0 )
     bad( "a row holds two reference variables" );
    v_ref_pos[ b ] = int( j );
    for( const auto & [ a , val ] : first )
     arcs[ b ].push_back( a );
    }
   }

  // the order of the blocks, each before those it references (Kahn)
  std::vector< std::size_t > deg( nb , 0 );
  for( const auto & s : arcs )
   for( const int a : s )
    ++deg[ std::size_t( a ) ];
  for( std::size_t b = 0 ; b < nb ; ++b )
   if( ! deg[ b ] )
    v_order.push_back( b );
  for( std::size_t i = 0 ; i < v_order.size() ; ++i )
   for( const int a : arcs[ v_order[ i ] ] )
    if( ! --deg[ std::size_t( a ) ] )
     v_order.push_back( std::size_t( a ) );
  if( v_order.size() != nb )
   bad( "the references of the blocks form a cycle" );

  // the variables that canonical() may change
  for( std::size_t v = 0 ; v < n ; ++v )
   if( ( v_row_block[ v ] >= 0 ) || ! blocks_of[ v ].empty() )
    v_moved.push_back( int( v ) );
  }

/*---------------------------------- QUERIES -------------------------------*/
 /// the number of the variables

 [[nodiscard]] std::size_t num_vars( void ) const noexcept {
  return( v_range.size() );
  }

 /// the number of the blocks

 [[nodiscard]] std::size_t num_blocks( void ) const noexcept {
  return( v_blocks.size() );
  }

 /// the block b

 [[nodiscard]] const ObjectBlock & block( std::size_t b ) const noexcept {
  return( v_blocks[ b ] );
  }

 /// the number of the objects of the block b

 [[nodiscard]] std::size_t size( std::size_t b ) const noexcept {
  return( v_base[ b + 1 ] - v_base[ b ] );
  }

/*------------------------------ PERMUTATIONS ------------------------------*/
 /// writes into var and val the map of the facts of the permutation perm
 /// of the objects, perm[ b ][ o ] the new place of the object o of the
 /// block b: the fact \f$ v = d \f$ goes to \f$ \mathrm{var}[ v ] =
 /// \mathrm{val}[ v ][ d ] \f$

 void permutation( const std::vector< std::vector< int > > & perm ,
                   std::vector< int > & var ,
                   std::vector< std::vector< int > > & val ) const {
  const std::size_t n = v_range.size();
  var.resize( n );
  val.resize( n );
  for( std::size_t v = 0 ; v < n ; ++v ) {
   var[ v ] = int( v );
   val[ v ].resize( std::size_t( v_range[ v ] ) );
   std::iota( val[ v ].begin() , val[ v ].end() , 0 );
   }
  for( std::size_t b = 0 ; b < v_blocks.size() ; ++b ) {
   const ObjectBlock & x = v_blocks[ b ];
   for( std::size_t o = 0 ; o < x.rows.size() ; ++o )
    for( std::size_t j = 0 ; j < x.rows[ o ].size() ; ++j )
     var[ std::size_t( x.rows[ o ][ j ] ) ] =
      x.rows[ std::size_t( perm[ b ][ o ] ) ][ j ];
   for( const auto & r : x.refs )
    for( std::size_t o = 0 ; o < r.val.size() ; ++o )
     val[ std::size_t( r.var ) ][ std::size_t( r.val[ o ] ) ] =
      r.val[ std::size_t( perm[ b ][ o ] ) ];
   }
  }

 /// true if the map of the facts var and val (as in permutation()) is that
 /// of a permutation of the objects, i.e., an element of the group H

 [[nodiscard]] bool contains( const std::vector< int > & var ,
                              const std::vector< std::vector< int > > & val )
  const {
  const std::size_t n = v_range.size();
  if( ( var.size() != n ) || ( val.size() != n ) )
   return( false );
  for( std::size_t v = 0 ; v < n ; ++v )
   if( ( var[ v ] < 0 ) || ( std::size_t( var[ v ] ) >= n ) ||
       ( val[ v ].size() != std::size_t( v_range[ v ] ) ) )
    return( false );
  std::vector< std::vector< int > > perm( v_blocks.size() );
  for( std::size_t b = 0 ; b < v_blocks.size() ; ++b ) {
   const ObjectBlock & x = v_blocks[ b ];
   std::vector< char > hit( size( b ) , 0 );
   for( std::size_t o = 0 ; o < size( b ) ; ++o ) {
    int p = -1;
    if( ! x.rows.empty() && ! x.rows[ o ].empty() ) {
     const auto t = std::size_t( var[ std::size_t( x.rows[ o ][ 0 ] ) ] );
     if( ( v_row_block[ t ] == int( b ) ) && ( v_row_pos[ t ] == 0 ) )
      p = v_row_obj[ t ];
     }
    else
     if( ! x.refs.empty() ) {
      const auto v = std::size_t( x.refs[ 0 ].var );
      const auto w = std::size_t( var[ v ] );
      const int d = val[ v ][ std::size_t( x.refs[ 0 ].val[ o ] ) ];
      if( ( d >= 0 ) && ( d < v_range[ w ] ) ) {
       const int i = v_name_obj[ v_fact_first[ w ] + std::size_t( d ) ];
       if( ( i >= 0 ) && ( v_obj_block[ std::size_t( i ) ] == int( b ) ) )
        p = i - int( v_base[ b ] );
       }
      }
    if( ( p < 0 ) || hit[ std::size_t( p ) ] )
     return( false );
    hit[ std::size_t( p ) ] = 1;
    perm[ b ].push_back( p );
    }
   }
  std::vector< int > pv;
  std::vector< std::vector< int > > pval;
  permutation( perm , pv , pval );
  return( ( pv == var ) && ( pval == val ) );
  }

/*------------------------------ CANONICAL STATE ---------------------------*/
 /// replaces the values x, one per variable, by those of the canonical
 /// state of their orbit under H, and if perm is not nullptr writes into
 /// it the permutation of the objects that maps the old x onto the new
 /// one, as in permutation()

 void canonical( std::span< int > x ,
                 std::vector< std::vector< int > > * perm = nullptr ) const {
  const std::size_t nb = v_blocks.size() , no = v_base.back();
  thread_local std::vector< int > ptr , sig , pos , y;
  thread_local std::vector< std::vector< int > > key;
  thread_local std::vector< std::vector< std::pair< int , int > > > kids;
  thread_local std::vector< std::size_t > idx;
  ptr.assign( no , -1 );
  sig.assign( no , 0 );
  pos.assign( no , 0 );
  if( key.size() < no ) {
   key.resize( no );
   kids.resize( no );
   }
  for( std::size_t i = 0 ; i < no ; ++i )
   kids[ i ].clear();
  const auto named = [ & ]( std::size_t v , int d ) {
   return( v_name_obj[ v_fact_first[ v ] + std::size_t( d ) ] );
   };

  // the object each object points to, and the children of each object
  for( std::size_t b = 0 ; b < nb ; ++b ) {
   if( v_ref_pos[ b ] < 0 )
    continue;
   const auto j = std::size_t( v_ref_pos[ b ] );
   for( std::size_t o = 0 ; o < size( b ) ; ++o ) {
    const auto v = std::size_t( v_blocks[ b ].rows[ o ][ j ] );
    const int p = named( v , x[ v ] );
    ptr[ v_base[ b ] + o ] = p;
    if( p >= 0 )
     kids[ std::size_t( p ) ].emplace_back( int( b ) ,
                                            int( v_base[ b ] + o ) );
    }
   }
  for( const int v : v_free ) {
   const int p = named( std::size_t( v ) , x[ std::size_t( v ) ] );
   if( p >= 0 )
    kids[ std::size_t( p ) ].emplace_back( int( nb ) + v , -1 );
   }

  // the signatures, each block before those it references
  for( const std::size_t b : v_order ) {
   const std::size_t k = size( b ) , base = v_base[ b ];
   const ObjectBlock & bl = v_blocks[ b ];
   for( std::size_t o = 0 ; o < k ; ++o ) {
    auto & kk = key[ base + o ];
    kk.clear();
    if( ! bl.rows.empty() )
     for( const int v : bl.rows[ o ] ) {
      const int d = x[ std::size_t( v ) ];
      const int p = named( std::size_t( v ) , d );
      kk.push_back( p < 0 ? d : -1 - v_obj_block[ std::size_t( p ) ] );
      }
    auto & c = kids[ base + o ];
    for( auto & [ kind , id ] : c )
     id = id < 0 ? 0 : sig[ std::size_t( id ) ];
    std::sort( c.begin() , c.end() );
    for( const auto & [ kind , s ] : c ) {
     kk.push_back( kind );
     kk.push_back( s );
     }
    }
   idx.resize( k );
   std::iota( idx.begin() , idx.end() , std::size_t( 0 ) );
   std::sort( idx.begin() , idx.end() , [ & ]( std::size_t a ,
                                               std::size_t c ) {
    return( key[ base + a ] < key[ base + c ] );
    } );
   int rank = 0;
   for( std::size_t r = 0 ; r < k ; ++r ) {
    if( r && ( key[ base + idx[ r - 1 ] ] < key[ base + idx[ r ] ] ) )
     ++rank;
    sig[ base + idx[ r ] ] = rank;
    }
   }

  // the new places, each block after those it references
  for( auto it = v_order.rbegin() ; it != v_order.rend() ; ++it ) {
   const std::size_t b = *it , k = size( b ) , base = v_base[ b ];
   const auto label = [ & ]( std::size_t o ) {
    const int p = ptr[ base + o ];
    return( p < 0 ? -1 : pos[ std::size_t( p ) ] );
    };
   idx.resize( k );
   std::iota( idx.begin() , idx.end() , std::size_t( 0 ) );
   std::sort( idx.begin() , idx.end() , [ & ]( std::size_t a ,
                                               std::size_t c ) {
    const int sa = sig[ base + a ] , sc = sig[ base + c ];
    return( ( sa < sc ) || ( ( sa == sc ) && ( label( a ) < label( c ) ) ) );
    } );
   for( std::size_t r = 0 ; r < k ; ++r )
    pos[ base + idx[ r ] ] = int( r );
   }

  // the image: the rows moved, the references renamed
  y.assign( x.begin() , x.end() );
  for( const int vi : v_moved ) {
   const auto v = std::size_t( vi );
   std::size_t t = v;
   if( v_row_block[ v ] >= 0 ) {
    const auto b = std::size_t( v_row_block[ v ] );
    const auto o = std::size_t( v_row_obj[ v ] );
    t = std::size_t( v_blocks[ b ].rows[ std::size_t(
                      pos[ v_base[ b ] + o ] ) ][ std::size_t(
                      v_row_pos[ v ] ) ] );
    }
   const int d = y[ v ];
   const std::size_t f = v_fact_first[ v ] + std::size_t( d );
   const int p = v_name_obj[ f ];
   if( p < 0 )
    x[ t ] = d;
   else {
    const auto a = std::size_t( v_obj_block[ std::size_t( p ) ] );
    x[ t ] = v_blocks[ a ].refs[ std::size_t( v_name_ref[ f ] ) ].val[
              std::size_t( pos[ std::size_t( p ) ] ) ];
    }
   }
  if( perm ) {
   perm->resize( nb );
   for( std::size_t b = 0 ; b < nb ; ++b )
    ( *perm )[ b ].assign( pos.begin() + std::ptrdiff_t( v_base[ b ] ) ,
                           pos.begin() + std::ptrdiff_t( v_base[ b + 1 ] ) );
   }
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 std::vector< int > v_range;                ///< the range of each variable
 std::vector< ObjectBlock > v_blocks;       ///< the blocks
 std::vector< std::size_t > v_base;         ///< the first object of each b
 std::vector< int > v_obj_block;            ///< the block of each object
 std::vector< int > v_row_block;            ///< by variable: its block,
 std::vector< int > v_row_obj;              ///< object and place in the
 std::vector< int > v_row_pos;              ///< row, -1 if in no row
 std::vector< int > v_ref_pos;              ///< by block: the place of the
                                            ///< reference in a row, or -1
 std::vector< std::size_t > v_order;        ///< each block before those it
                                            ///< references
 std::vector< int > v_free;                 ///< the free references
 std::vector< int > v_moved;                ///< the variables of the blocks
 std::vector< std::size_t > v_fact_first;   ///< the first fact of each v
 std::vector< int > v_name_obj;             ///< by fact: the object named,
 std::vector< int > v_name_ref;             ///< or -1, and its reference

 };  // end( class( ObjectBlocks ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_ObjectBlocks */

/*--------------------------------------------------------------------------*/
/*------------------------- End File ObjectBlocks.h ------------------------*/
/*--------------------------------------------------------------------------*/
