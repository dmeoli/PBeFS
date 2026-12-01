/*--------------------------------------------------------------------------*/
/*--------------------------- File dist_hash.hpp ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The base class DistributionHash that the domains and the Zobrist tables
 * of Hash-Distributed-Astar include from dist_hash.hpp, a file missing
 * from that repository: the hash of a state that gives its owner thread,
 * overridden by Zobrist, MSAZobrist and StripsZobrist.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Università di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/

#ifndef DIST_HASH_HPP_
#define DIST_HASH_HPP_

template< class D > struct DistributionHash {
 virtual unsigned int dist_h( const typename D::State & ) const {
  return( 0 );
  }
 virtual ~DistributionHash() {}
 };

#endif

/*--------------------------------------------------------------------------*/
/*------------------------- End File dist_hash.hpp -------------------------*/
/*--------------------------------------------------------------------------*/
