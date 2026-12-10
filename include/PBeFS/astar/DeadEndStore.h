/*--------------------------------------------------------------------------*/
/*--------------------------- File DeadEndStore.h --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the store of the dead ends that any heuristic proves:
 * the class DeadEndStore, the functions dead_ends() that read them off an
 * abstraction or a table of a cost partitioning, and the Domain
 * DeadEndPruningDomain, which does not generate the states that the store
 * proves dead ends.
 *
 * A source of dead ends is a map \f$ \alpha \f$ from the states to
 * \f$ [ 0 , N ) \f$ and a set \f$ X \subseteq [ 0 , N ) \f$ such that no
 * state s with \f$ \alpha( s ) \in X \f$ reaches a goal: e.g., an
 * abstraction and its abstract states that reach no abstract goal (with no
 * abstract state pruned [see FactoredDomain.h], or on the reachable states
 * only otherwise), or a table of a cost partitioning and its entries
 * cp_dead_end [see CostPartitioning.h]. A state is a dead end of the store
 * if one of its sources says so, a test of one bit per source once the
 * map is computed.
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

#ifndef __PBeFS_DeadEndStore
 #define __PBeFS_DeadEndStore
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>

#include <atomic>

#include <bit>

#include <cstddef>

#include <cstdint>

#include <functional>

#include <memory>

#include <mutex>

#include <span>

#include <stdexcept>

#include <utility>

#include <vector>

#include "PBeFS/astar/CostPartitioning.h"

#include "PBeFS/astar/Domain.h"

#include "PBeFS/astar/Node.h"

#include "PBeFS/astar/PermutationPDB.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the abstract states of s that reach no abstract goal, by any label
/** A backward search from the goals over all the transitions: the states
 * whose distance is \f$ +\infty \f$ under every finite cost function. */

template< LabelledSpace S >
[[nodiscard]] std::vector< char > dead_ends( const S & s )
{
 std::vector< char > dead( s.size() , 1 );
 std::vector< std::uint64_t > stack;
 s.for_each_goal( [ & ]( std::uint64_t g ) {
  if( dead[ g ] ) {
   dead[ g ] = 0;
   stack.push_back( g );
   }
  } );
 while( ! stack.empty() ) {
  const std::uint64_t b = stack.back();
  stack.pop_back();
  s.for_each_labelled_predecessor( b , [ & ]( std::uint64_t a ,
                                              std::uint32_t ) {
   if( dead[ a ] ) {
    dead[ a ] = 0;
    stack.push_back( a );
    }
   } );
  }
 return( dead );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the entries cp_dead_end of a table of a cost partitioning

[[nodiscard]] inline std::vector< char > dead_ends(
 std::span< const std::int32_t > table )
{
 std::vector< char > dead( table.size() );
 for( std::size_t i = 0 ; i < table.size() ; ++i )
  dead[ i ] = table[ i ] == cp_dead_end;
 return( dead );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS DeadEndStore ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the dead ends published by any heuristic
/** The sources are appended by publish() and never moved: publish() may
 * run while searches read the store on other threads, which see each
 * source once it is complete, so that a state may become a dead end during
 * a search; since each source holds only states that reach no goal, the
 * pruning stays safe. */

template< class State >
class DeadEndStore {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 /// the map of a source
 using map_type = std::function< std::uint64_t( const State & ) >;

/*------------------------------ CONSTRUCTOR -------------------------------*/

 DeadEndStore( void ) = default;

 DeadEndStore( const DeadEndStore & ) = delete;

 DeadEndStore & operator=( const DeadEndStore & ) = delete;

/*------------------------------ PUBLISHING --------------------------------*/
 /// appends the source of the map and of the abstract states marked in
 /// dead; returns its index, or -1 (and stores nothing) if none is marked
 /** Throws std::invalid_argument if map is empty. */

 std::ptrdiff_t publish( map_type map , const std::vector< char > & dead ) {
  if( ! map )
   throw( std::invalid_argument( "DeadEndStore::publish: no map" ) );
  auto x = std::make_unique< Source >();
  x->map = std::move( map );
  x->bits.assign( ( dead.size() + 63 ) / 64 , 0 );
  for( std::size_t i = 0 ; i < dead.size() ; ++i )
   if( dead[ i ] ) {
    x->bits[ i / 64 ] |= std::uint64_t( 1 ) << ( i % 64 );
    ++x->count;
    }
  if( x->count == 0 )
   return( -1 );
  const std::lock_guard< std::mutex > lock( f_mutex );
  const std::size_t k = f_count.load( std::memory_order_relaxed );
  slot( k ) = std::move( x );
  f_count.store( k + 1 , std::memory_order_release );
  return( std::ptrdiff_t( k ) );
  }

/*---------------------- METHODS FOR READING THE DATA ----------------------*/
 /// the number of the sources published so far

 [[nodiscard]] std::size_t num_sources( void ) const noexcept {
  return( f_count.load( std::memory_order_acquire ) );
  }

 /// the number of the abstract states of the source k that are dead ends

 [[nodiscard]] std::size_t num_dead( std::size_t k ) const {
  return( slot( k )->count );
  }

/*-------------------------------- LOOKUPS ---------------------------------*/
 /// true if a source proves s a dead end

 [[nodiscard]] bool is_dead_end( const State & s ) const {
  const std::size_t n = num_sources();
  for( std::size_t k = 0 ; k < n ; ++k ) {
   const Source & x = *slot( k );
   const std::uint64_t a = x.map( s );
   if( ( a / 64 < x.bits.size() ) && ( ( x.bits[ a / 64 ] >> ( a % 64 ) ) &
                                       1 ) )
    return( true );
   }
  return( false );
  }

 /// the heuristic of the store: infinite_cost< Cost >() on a dead end, 0
 /// otherwise

 template< class Cost = std::int64_t >
 [[nodiscard]] Cost heuristic( const State & s ) const {
  return( is_dead_end( s ) ? infinite_cost< Cost >() : Cost( 0 ) );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 /// a source
 struct Source {
  map_type map;                            ///< the map
  std::vector< std::uint64_t > bits;       ///< the dead ends
  std::size_t count = 0;                   ///< how many
  };

 static constexpr unsigned c_segments = 40;     ///< up to 2^40 sources

 // the slot of the source k, in the segment of 2^j slots, j = log2( k + 1 )
 std::unique_ptr< Source > & slot( std::size_t k ) const {
  const unsigned j = unsigned( std::bit_width( k + 1 ) ) - 1;
  const std::size_t i = k + 1 - ( std::size_t( 1 ) << j );
  if( ! a_segments[ j ] )
   a_segments[ j ].reset( new std::unique_ptr< Source >[ std::size_t( 1 ) <<
                                                         j ] );
  return( a_segments[ j ][ i ] );
  }

 std::atomic< std::size_t > f_count{ 0 };       ///< the sources
 std::mutex f_mutex;                            ///< for publish()
 mutable std::array< std::unique_ptr< std::unique_ptr< Source >[] > ,
                     c_segments > a_segments;   ///< the slots

 };  // end( class( DeadEndStore ) )

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS DeadEndPruningDomain ----------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// the heuristic of a DeadEndStore in the cost type of a Domain
 template< class State , class Cost >
 struct dead_end_lookup {
  const DeadEndStore< State > * store;
  [[nodiscard]] Cost operator()( const State & s ) const {
   return( store->template heuristic< Cost >( s ) );
   }
  };

 /// holds the lookup before the PDBDomain that refers to it
 template< class State , class Cost >
 struct dead_end_lookup_holder {
  dead_end_lookup< State , Cost > f_lookup;
  };

 }  // end( namespace detail )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain that does not generate the states a DeadEndStore proves dead
/// ends
/** A PDBDomain [see PermutationPDB.h] whose heuristic is that of D, or
 * infinite_cost() on a dead end of the store, plus heuristic_or_dead()
 * [see DeadEndDomain]: the successors that the store proves dead ends are
 * not generated, and the other values of the heuristic are those of D. */

template< Domain D >
class DeadEndPruningDomain
 : private detail::dead_end_lookup_holder< state_t< D > , cost_t< D > > ,
   public PDBDomain< D , detail::dead_end_lookup< state_t< D > ,
                                                  cost_t< D > > > {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 using state_type = state_t< D >;                 ///< the state type
 using cost_type = cost_t< D >;                   ///< the cost type
 using Holder = detail::dead_end_lookup_holder< state_type , cost_type >;
 using Base = PDBDomain< D , detail::dead_end_lookup< state_type ,
                                                      cost_type > >;

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// constructor, taking the Domain and the store (which must outlive the
 /// DeadEndPruningDomain)

 DeadEndPruningDomain( const D & d ,
                       const DeadEndStore< state_type > & store )
  : Holder{ { &store } } , Base( d , this->f_lookup ) {}

 DeadEndPruningDomain( const DeadEndPruningDomain & x )
  : Holder{ x.f_lookup } , Base( x.domain() , this->f_lookup ) {}

/*------------------------- METHODS OF THE DOMAIN --------------------------*/

 [[nodiscard]] cost_type heuristic_or_dead( const state_type & s ) const {
  return( Base::heuristic( s ) );
  }

 template< class F >
 void for_each_successor( const state_type & s , cost_type h , F && f ) const
 {
  Base::for_each_successor( s , h , [ & ]( const state_type & t ,
                                           cost_type c , cost_type ht ) {
   if( ht != infinite_cost< cost_type >() )
    f( t , c , ht );
   } );
  }

 template< class F >
 void for_each_successor( const state_type & s , cost_type h ,
                          std::uint8_t op , F && f ) const
  requires OperatorDomain< D > {
  Base::for_each_successor( s , h , op , [ & ]( const state_type & t ,
                                                cost_type c , cost_type ht ,
                                                std::uint8_t o ) {
   if( ht != infinite_cost< cost_type >() )
    f( t , c , ht , o );
   } );
  }

 };  // end( class( DeadEndPruningDomain ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_DeadEndStore */

/*--------------------------------------------------------------------------*/
/*------------------------ End File DeadEndStore.h -------------------------*/
/*--------------------------------------------------------------------------*/
