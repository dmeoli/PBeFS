/*--------------------------------------------------------------------------*/
/*--------------------------- File RandomTree.h ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for RandomTree, a random tree of integer bounds with many
 * ties, as a problem of the Branch-and-Bound (B&B) to minimize; it is an
 * example of the B&B layer, outside the engine, made to count what the
 * searches do when the bounds tie and the evaluator evaluates the children
 * as soon as it generates them.
 *
 * Every node but those of depth \f$ D \f$ has \f$ b \f$ children, and a
 * node is identified by a word of 64 bits, the child \f$ k \f$ of the node
 * \f$ u \f$ having the word \f$ \mathrm{splitmix64}( u b + k + 1 + s ) \f$
 * for the seed \f$ s \f$, from which its draws are made: its bound is that
 * of its parent (0 at the root) plus 0 with the probability zero (in
 * percent) and an integer drawn uniformly in \f$ [ 1 , \iota ] \f$
 * otherwise, \f$ \iota \f$ being inc, and it has a feasible value, its bound
 * plus an integer drawn uniformly in \f$ [ 0 , \sigma ] \f$ (slack) and
 * rounded up to a multiple of grain, with the probability feas (in
 * percent), or always at the depth \f$ D \f$, where the nodes have no
 * child. With a grain \f$ q > 1 \f$ the feasible values are multiples of
 * \f$ q \f$ and the bounds are not, as the integer values and the bounds
 * of a relaxation, so that an absolute tolerance \f$ \tau_a = q - 1 \f$
 * prunes every node that cannot hold a better value. The bounds of the
 * nodes of a path do not decrease, and each feasible value is at least the
 * bound of its node, so that (A1) to (A4) of the documentation hold with
 * the subset of a node being the feasible values of its subtree.
 *
 * Without eager, a child is given with the estimate \f$ -\infty \f$, and its
 * bound and feasible value come with its evaluation; with eager, a child is
 * given with its bound as the estimate, as an evaluator does that
 * evaluates the children at once, and, with values too, with its feasible
 * value if it has one [see BBEvaluator]. The nodes are trivially copyable.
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

#ifndef __PBeFS_RandomTree
 #define __PBeFS_RandomTree
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cstdint>

#include <optional>

#include "PBeFS/bnb/BranchAndBound.h"

#include "ADS/dictionary/RandomHashing.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS RandomTree ----------------------------*/
/*--------------------------------------------------------------------------*/
/// a random tree of integer bounds with ties

struct RandomTree {

 using value_type = long;         ///< the type of the values

 /// a node: its word, its depth, its bound and its feasible value, if any
 struct node_type {
  std::uint64_t id = 0;          ///< the word of its draws
  unsigned depth = 0;            ///< its depth
  long bound = 0;                ///< its bound
  bool has = false;              ///< true if it has a feasible value
  long value = 0;                ///< ... that value
  };

 static constexpr Sense sense = Sense::minimize;

 unsigned b = 2;                  ///< the children of a node
 unsigned D = 16;                 ///< the depth of the leaves
 std::uint64_t seed = 1;          ///< the seed s
 unsigned zero = 50;              ///< the % of increments 0 of the bound
 long inc = 3;                    ///< the largest increment
 unsigned feas = 5;               ///< the % of nodes with a feasible value
 long slack = 4;                  ///< the largest slack of a value
 long grain = 1;                  ///< the feasible values its multiples
 bool eager = false;              ///< the children with their bounds
 bool values = false;             ///< ... and their feasible values

 node_type root( void ) const { return( make( 0 , 0 , 0 ) ); }

 BasicEvaluation< long > evaluate( node_type & n ) const {
  BasicEvaluation< long > e;
  e.bound = n.bound;
  if( n.has )
   e.feasible = n.value;
  return( e );
  }

 template< class F >
 void branch( const node_type & n , F && f ) const {
  if( n.depth >= D )
   return;
  for( unsigned k = 0 ; k < b ; ++k ) {
   node_type c = make( n.id * b + k + 1 , n.depth + 1 , n.bound );
   if( ! eager )
    f( std::move( c ) , - BBValueTraits< long >::infinity() );
   else
    if( values && c.has ) {
     const long v = c.value;
     const long e = c.bound;
     f( std::move( c ) , e , std::optional< long >( v ) );
     }
    else {
     const long e = c.bound;
     f( std::move( c ) , e );
     }
   }
  }

 std::uint64_t hash( const node_type & n ) const {
  return( ADS::splitmix64( n.id ) );
  }

 private:

 // the node of the given word and depth, child of a node of bound pb
 node_type make( std::uint64_t u , unsigned depth , long pb ) const {
  node_type n;
  n.id = ADS::splitmix64( u + seed );
  n.depth = depth;
  std::uint64_t r = n.id;
  const auto draw = [ & ]( std::uint64_t m ) {
   r = ADS::splitmix64( r );
   return( r % m );
   };
  n.bound = pb;
  if( depth > 0 )
   if( draw( 100 ) >= zero )
    n.bound += 1 + long( draw( std::uint64_t( inc ) ) );
  n.has = ( depth >= D ) || ( draw( 100 ) < feas );
  if( n.has ) {
   const long v = n.bound + long( draw( std::uint64_t( slack ) + 1 ) );
   const long q = grain > 0 ? grain : 1;
   n.value = ( v >= 0 ? ( v + q - 1 ) / q : v / q ) * q;
   }
  return( n );
  }

 };  // end( struct( RandomTree ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_RandomTree */

/*--------------------------------------------------------------------------*/
/*------------------------- End File RandomTree.h --------------------------*/
/*--------------------------------------------------------------------------*/
