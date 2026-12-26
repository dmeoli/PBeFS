/*--------------------------------------------------------------------------*/
/*---------------------------- File Knapsack.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the struct template BasicKnapsack, a 0-1 knapsack
 * problem that implements the BranchAndBound concept [see
 * BranchAndBound.h] with values of a given type, and Knapsack, the one with
 * values of type double, with the
 * random instances of the classes of Pisinger and the dynamic program that
 * gives their optimal value; the tests and the benchmark of the
 * Branch-and-Bound share it.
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

#ifndef __PBeFS_Knapsack
 #define __PBeFS_Knapsack
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <cstddef>

#include <cstdint>

#include <cmath>

#include <cstring>

#include <iterator>

#include <fstream>

#include <limits>

#include <memory>

#include <optional>

#include <random>

#include <stdexcept>

#include <string>

#include <type_traits>

#include <utility>

#include <vector>

#include "PBeFS/bnb/BBModifications.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS BasicKnapsack ---------------------------*/
/*--------------------------------------------------------------------------*/
/// a 0-1 knapsack, its items sorted by decreasing ratio of profit to weight
/** A node fixes the first \f$ k \f$ items, its bound is the one of the
 * fractional relaxation of Dantzig, the greedy completion of the node is
 * its feasible value, and it is branched on the item \f$ k \f$; a node
 * over the capacity is infeasible. The children get the bound of their
 * parent, the one that takes the item (that of the greedy order) first,
 * and the item is taken only if it fits; with explicit_children,
 * they get their own bound, and the item is taken anyway, giving a child
 * that is found infeasible when it is evaluated if it does not fit. With
 * an integer type V the bound is rounded down, which is still a bound since
 * the profits are integer, so that a node whose bound rounds down to the
 * incumbent is pruned. With nary, a node has instead a child for each item
 * i not fixed that fits, which takes it and leaves out the items between
 * the fixed ones and i, with its own bound as estimate: the tree of the
 * subsets by their next item, in which a chain of items left out is one
 * edge. With martello_toth, the bound is the U2 of Martello
 * and Toth (1977), the larger of those of the two subproblems that leave
 * out and that take the critical item, each relaxed as by Dantzig, which is
 * at most that of Dantzig. A node holds the items it takes as a chain of
 * cells shared with its ancestors, one cell per item taken, so that it
 * costs \f$ O( 1 ) \f$ memory on top of the cells, and items( m ) gives
 * them as a vector. The knapsack is a DominatingBranchAndBound: a node of
 * k items fixed, weight W and profit P dominates one of the same k, weight
 * \f$ W' \ge W \f$ and profit \f$ P' \le P \f$, since each completion of
 * the second fits in the first with a profit not smaller, as in the
 * dynamic programming of Pisinger (1997); the nodes are compared within a
 * key of k and W, i.e., among those of equal weight. The nodes travel
 * between the processes of MPI by serialize() and deserialize().
 * set_capacity() and set_profit() change
 * the data and return the typed modifications that tell an incremental
 * search what changed [see IncrementalBranchAndBound], which they also
 * tell to the observers of subject(), a subject of the policy Obs of ADS
 * (none with ADS::NoObservers, the default, at no cost). */

template< class V = double , class Obs = ADS::NoObservers >
struct BasicKnapsack {

 using value_type = V;            ///< the type of the values

 /// an item taken by a node, and the cell of the one taken before it
 struct Taken {
  std::shared_ptr< const Taken > prev;   ///< the cell before, if any
  std::uint32_t item = 0;                ///< the item

  Taken( std::shared_ptr< const Taken > p , std::uint32_t i )
   : prev( std::move( p ) ) , item( i ) {}

  Taken( const Taken & ) = delete;
  Taken & operator=( const Taken & ) = delete;

  // releases the chain one cell at a time, with no recursion
  ~Taken() {
   std::shared_ptr< const Taken > c = std::move( prev );
   while( c && ( c.use_count() == 1 ) )
    c = std::move( const_cast< Taken & >( *c ).prev );
   }
  };

 struct node_type {
  std::size_t k = 0;              ///< the items fixed
  long weight = 0;                ///< the weight of those taken
  long profit = 0;                ///< their profit
  /// the items taken, the last one first
  std::shared_ptr< const Taken > taken;

  /// true if the node takes the item i
  [[nodiscard]] bool takes( std::size_t i ) const {
   for( const Taken * c = taken.get() ; c && ( c->item >= i ) ;
        c = c->prev.get() )
    if( c->item == i )
     return( true );
   return( false );
   }

  /// the items taken among the first m, as 1 in a vector of m entries
  [[nodiscard]] std::vector< char > items( std::size_t m ) const {
   std::vector< char > x( m , 0 );
   for( const Taken * c = taken.get() ; c ; c = c->prev.get() )
    if( c->item < m )
     x[ c->item ] = 1;
   return( x );
   }

  /// the node with the item i (not taken, after those taken) taken
  void take( std::size_t i , long wi , long pi ) {
   taken = std::make_shared< Taken >( std::move( taken ) ,
                                      std::uint32_t( i ) );
   weight += wi;
   profit += pi;
   }
  };

 /// the state of a node that the dominance compares
 struct dominance_type {
  std::size_t k;                  ///< the items fixed
  long weight;                    ///< the weight of those taken
  long profit;                    ///< their profit
  };

 static constexpr Sense sense = Sense::maximize;

 std::vector< long > p;           ///< the profits
 std::vector< long > w;           ///< the weights
 long cap = 0;                    ///< the capacity
 bool explicit_children = false;  ///< own bounds, infeasible children
 bool martello_toth = false;      ///< the bound U2 of Martello and Toth
 bool nary = false;               ///< a child for each next item taken

 node_type root( void ) const {
  return( node_type() );
  }

 // the value of the greedy completion of n
 long greedy( const node_type & n ) const {
  long r = cap - n.weight , v = n.profit;
  for( std::size_t i = n.k ; i < p.size() ; ++i )
   if( w[ i ] <= r ) {
    r -= w[ i ];
    v += p[ i ];
    }
  return( v );
  }

 // the items taken by the greedy completion of n, of profit greedy( n ):
 // those taken by n and, after them, each item that still fits
 std::vector< char > solution( const node_type & n ) const {
  std::vector< char > x = n.items( p.size() );
  long r = cap - n.weight;
  for( std::size_t i = n.k ; i < p.size() ; ++i )
   if( w[ i ] <= r ) {
    r -= w[ i ];
    x[ i ] = 1;
    }
  return( x );
  }

 BasicEvaluation< V > evaluate( node_type & n ) const {
  BasicEvaluation< V > e;
  if( n.weight > cap ) {
   e.infeasible = true;
   return( e );
   }
  long r = cap - n.weight;
  double b = double( n.profit );
  std::size_t j = n.k;
  for( ; ( j < p.size() ) && ( w[ j ] <= r ) ; ++j ) {
   r -= w[ j ];
   b += double( p[ j ] );
   }
  if( martello_toth && ( j < p.size() ) ) {
   // U2: the critical item left out, the next one in the fraction that
   // fills r, or taken, the one before it giving back what it lacks
   double u0 = b , u1 = - std::numeric_limits< double >::infinity();
   if( j + 1 < p.size() )
    u0 += double( p[ j + 1 ] ) * double( r ) / double( w[ j + 1 ] );
   if( j > n.k )
    u1 = b + double( p[ j ] ) - double( w[ j ] - r ) *
         double( p[ j - 1 ] ) / double( w[ j - 1 ] );
   if constexpr( std::is_integral_v< V > ) {
    u0 = std::floor( u0 );
    u1 = std::floor( u1 );
    }
   b = std::max( u0 , u1 );
   }
  else
   if( j < p.size() )
    b += double( p[ j ] ) * double( r ) / double( w[ j ] );
  if constexpr( std::is_integral_v< V > )
   e.bound = V( std::floor( b ) );
  else
   e.bound = V( b );
  e.feasible = V( greedy( n ) );
  return( e );
  }

 template< class F >
 void branch( const node_type & n , F && f ) const {
  if( n.k == p.size() )
   return;
  const V none = BBValueTraits< V >::infinity();
  if( nary ) {
   // the child of i takes the item i, leaves out the items k to i - 1 and
   // fixes the items up to i, with its own bound as estimate
   for( std::size_t i = n.k ; i < p.size() ; ++i )
    if( n.weight + w[ i ] <= cap ) {
     node_type t = n;
     t.k = i + 1;
     t.take( i , w[ i ] , p[ i ] );
     const V bt = evaluate( t ).bound;
     f( std::move( t ) , bt );
     }
   return;
   }
  // the item k taken first and left out last, so that with ties a depth
  // first search goes on with the item taken, as the greedy order does
  const auto bound = [ & ]( node_type & x ) {
   if( ! explicit_children )
    return( none );
   const BasicEvaluation< V > e = evaluate( x );
   return( e.infeasible ? none : e.bound );
   };
  node_type c = n;
  ++c.k;
  const bool fits = explicit_children || ( n.weight + w[ n.k ] <= cap );
  if( fits ) {
   node_type t = c;
   t.take( n.k , w[ n.k ] , p[ n.k ] );
   const V bt = bound( t );
   f( std::move( t ) , bt );
   }
  const V bc = bound( c );
  f( std::move( c ) , bc );
  }

 std::uint64_t hash( const node_type & n ) const {
  return( ADS::splitmix64( ( std::uint64_t( n.k ) << 40 ) ^
                 ( std::uint64_t( n.weight ) << 20 ) ^
                 std::uint64_t( n.profit ) ) );
  }

 V estimate( const node_type & n ) const {
  return( V( greedy( n ) ) );
  }

 /// the key of the dominance: the items fixed and the weight
 std::uint64_t dominance_key( const node_type & n ) const {
  return( ADS::splitmix64( ( std::uint64_t( n.k ) << 40 ) ^
                           std::uint64_t( n.weight ) ) );
  }

 /// the state of n that the dominance compares
 dominance_type dominance_state( const node_type & n ) const {
  return( dominance_type{ n.k , n.weight , n.profit } );
  }

 /// true if a node of the state a dominates one of the state b: the same
 /// items fixed, a weight not larger and a profit not smaller
 bool dominates( const dominance_type & a , const dominance_type & b )
  const {
  return( ( a.k == b.k ) && ( a.weight <= b.weight ) &&
          ( a.profit >= b.profit ) );
  }

 // the bytes of a node, for MPI
 void serialize( const node_type & n , std::vector< char > & out ) const {
  const auto put = [ & ]( const auto & v ) {
   const std::size_t s = out.size();
   out.resize( s + sizeof( v ) );
   std::memcpy( out.data() + s , & v , sizeof( v ) );
   };
  put( n.k );
  put( n.weight );
  put( n.profit );
  std::vector< std::uint32_t > t;     // the items taken, in increasing order
  for( const Taken * c = n.taken.get() ; c ; c = c->prev.get() )
   t.push_back( c->item );
  put( std::uint64_t( t.size() ) );
  for( auto i = t.rbegin() ; i != t.rend() ; ++i )
   put( *i );
  }

 // the node from the bytes at in, moving in past them; throws
 // std::runtime_error if end is given and the bytes before it hold no whole
 // node, e.g., in a truncated checkpoint
 node_type deserialize( const char * & in , const char * end = nullptr )
  const {
  node_type n;
  std::uint64_t m = 0;                // the items taken
  const auto truncated = [ & ]( std::size_t bytes ) {
   if( end && ( std::size_t( end - in ) < bytes ) )
    throw( std::runtime_error( "BasicKnapsack::deserialize: truncated "
                               "node" ) );
   };
  const auto corrupted = [ & ]( bool bad ) {
   if( end && bad )
    throw( std::runtime_error( "BasicKnapsack::deserialize: corrupted "
                               "node" ) );
   };
  truncated( sizeof( n.k ) + sizeof( n.weight ) + sizeof( n.profit ) +
             sizeof( m ) );
  std::memcpy( & n.k , in , sizeof( n.k ) );
  in += sizeof( n.k );
  corrupted( n.k > p.size() );
  std::memcpy( & n.weight , in , sizeof( n.weight ) );
  in += sizeof( n.weight );
  std::memcpy( & n.profit , in , sizeof( n.profit ) );
  in += sizeof( n.profit );
  std::memcpy( & m , in , sizeof( m ) );
  in += sizeof( m );
  corrupted( m > n.k );
  truncated( std::size_t( m ) * sizeof( std::uint32_t ) );
  for( std::uint64_t j = 0 ; j < m ; ++j ) {
   std::uint32_t i;
   std::memcpy( & i , in , sizeof( i ) );
   in += sizeof( i );
   corrupted( ( i >= n.k ) || ( n.taken && ( i <= n.taken->item ) ) );
   n.taken = std::make_shared< Taken >( std::move( n.taken ) , i );
   }
  return( n );
  }

 // the optimal value, by the dynamic program on the capacity
 long optimum( void ) const {
  std::vector< long > best( std::size_t( cap ) + 1 , 0 );
  for( std::size_t i = 0 ; i < p.size() ; ++i )
   for( long c = cap ; c >= w[ i ] ; --c )
    best[ c ] = std::max( best[ c ] , best[ c - w[ i ] ] + p[ i ] );
  return( best[ cap ] );
  }

 // a random instance of the class of Pisinger cls + 1 (cls 0 uncorrelated,
 // 1 weakly correlated, 2 strongly correlated: the classes 1, 2 and 3 of
 // Pisinger), of n items of weight at most r, the capacity half the total
 // weight
 static BasicKnapsack random( int cls , std::size_t n , long r ,
                         std::uint64_t seed ) {
  std::mt19937_64 gen( seed );
  std::vector< std::pair< long , long > > it( n );
  long tw = 0;
  for( auto & [ pi , wi ] : it ) {
   wi = 1 + long( random_below( gen , std::uint64_t( r ) ) );
   if( cls == 0 )
    pi = 1 + long( random_below( gen , std::uint64_t( r ) ) );
   else
    if( cls == 1 )
     pi = std::max( 1L , wi - r / 10 + long( random_below(
                                   gen , std::uint64_t( r / 5 + 1 ) ) ) );
    else
     pi = wi + r / 10;
   tw += wi;
   }
  std::sort( it.begin() , it.end() , []( const auto & a , const auto & b ) {
   return( a.first * b.second > b.first * a.second );
   } );
  BasicKnapsack kp;
  for( const auto & [ pi , wi ] : it ) {
   kp.p.push_back( pi );
   kp.w.push_back( wi );
   }
  kp.cap = tw / 2;
  return( kp );
  }

 /// a modification of the problem [see BBModifications.h]
 using Modification = BBModification< node_type , V >;

 /// the profits that the item j may take with the items still sorted by
 /// decreasing ratio of profit to weight, which the bound needs
 std::pair< long , long > profit_range( std::size_t j ) const {
  const long lo = j + 1 < p.size() ?
                  ( p[ j + 1 ] * w[ j ] + w[ j + 1 ] - 1 ) / w[ j + 1 ] : 1;
  const long hi = j > 0 ? p[ j - 1 ] * w[ j ] / w[ j - 1 ] : 2 * p[ j ];
  return( std::pair( std::max( lo , 1L ) , hi ) );
  }

 /// sets the capacity to c, returning the events that tell the change to
 /// an incremental search [see IncrementalBranchAndBound]: a restriction
 /// if c is smaller, of the nodes some completion of which no longer fits,
 /// and an enlargement if c is larger, of the nodes that fit in c and some
 /// completion of which did not fit, the bound of each node raised by the
 /// extra capacity times the ratio of its first free item, which raises
 /// its fractional bound by no more (and every bound of the tree is the
 /// fractional bound of the node or of an ancestor, or of a child itself
 /// with explicit_children), and the bound of each node that did not fit
 /// unknown, since the bound held for it is that of an ancestor, which may
 /// be below its own profit; with martello_toth the bound of a node is
 /// instead its fractional bound in c, since U2 may rise by more than that
 /// (one free item of weight and profit 10 in a residual capacity 9 has
 /// U2 = 0 above the profit of the node, and 10 with one unit more);
 /// throws std::logic_error for an enlargement without explicit_children,
 /// whose children that did not fit were never generated. The event is built only if returned or if an observer of
 /// subject() wants it, and the vector is empty unless returned
 std::vector< Modification > set_capacity( long c , bool returned = true ) {
  std::vector< Modification > ev;
  if( c == cap )
   return( ev );
  if( ( c > cap ) && ! explicit_children )
   throw( std::logic_error( "BasicKnapsack::set_capacity: a larger "
                            "capacity needs explicit_children" ) );
  if( ! ( returned ||
          f_sub.template wants< BBRegionRestricted< node_type , V > >() ||
          f_sub.template wants< BBRegionEnlarged< node_type , V > >() ) ) {
   cap = c;
   return( ev );
   }
  std::vector< long > rest( w.size() + 1 , 0 );   // the weight of i, ...
  for( std::size_t i = w.size() ; i-- > 0 ; )
   rest[ i ] = rest[ i + 1 ] + w[ i ];
  if( c < cap )
   ev.push_back( BBRegionRestricted< node_type , V >{
                  [ rest , c ]( const node_type & n ) {
                   return( n.weight + rest[ n.k ] > c );
                   } } );
  else {
   const long d = c - cap , old = cap;
   ev.push_back( BBRegionEnlarged< node_type , V >{
                  [ rest , c , old ]( const node_type & n ) {
                   return( ( n.weight <= c ) && ( n.weight + rest[ n.k ] >
                                                  old ) );
                   } ,
                  [ pp = p , ww = w , d , old , c ,
                    mt = martello_toth ]( const node_type & n , V b )
                  -> std::optional< V > {
                   if( mt ) {    // U2 may rise more: the LP bound in c
                    long r = c - n.weight;
                    double u = double( n.profit );
                    std::size_t j = n.k;
                    for( ; ( j < pp.size() ) && ( ww[ j ] <= r ) ; ++j ) {
                     r -= ww[ j ];
                     u += double( pp[ j ] );
                     }
                    if( j < pp.size() )
                     u += double( pp[ j ] ) * double( r ) / double( ww[ j ] );
                    if constexpr( std::is_integral_v< V > )
                     return( V( std::floor( u ) ) );
                    else
                     return( V( u ) );
                    }
                   if( n.weight > old )        // b is not its own bound
                    return( std::nullopt );
                   if( n.k == pp.size() )
                    return( b );
                   if constexpr( std::is_integral_v< V > )
                    return( V( b + ( d * pp[ n.k ] + ww[ n.k ] - 1 ) /
                                   ww[ n.k ] ) );
                   else
                    return( V( b + double( d ) * double( pp[ n.k ] ) /
                                   double( ww[ n.k ] ) ) );
                   } } );
   }
  cap = c;
  detail::bb_tell( f_sub , ev );
  if( ! returned )
   ev.clear();
  return( ev );
  }

 /// sets the profit of the item j to pj, which must be in its
 /// profit_range( j ), returning the events that tell the change: the
 /// objective changes on the nodes that do not leave j out, by exactly the
 /// change of the profit if they take it and by at most it otherwise, and
 /// the profits stored in the nodes are recomputed (by the problem, which
 /// must outlive the events); throws std::invalid_argument if pj is out of
 /// the range. The events are built only if returned or wanted by an
 /// observer of subject(), and the vector is empty unless returned
 std::vector< Modification > set_profit( std::size_t j , long pj ,
                                         bool returned = true ) {
  const auto [ lo , hi ] = profit_range( j );
  if( ( pj < lo ) || ( pj > hi ) )
   throw( std::invalid_argument( "BasicKnapsack::set_profit: the items "
                                 "would not be sorted" ) );
  std::vector< Modification > ev;
  const long d = pj - p[ j ];
  if( d == 0 )
   return( ev );
  if( ! ( returned ||
          f_sub.template wants< BBObjectiveChanged< node_type , V > >() ||
          f_sub.template wants< BBNodesUpdated< node_type > >() ) ) {
   p[ j ] = pj;
   return( ev );
   }
  ev.push_back( BBObjectiveChanged< node_type , V >{
                 [ j ]( const node_type & n ) {
                  return( ( n.k <= j ) || n.takes( j ) );
                  } ,
                 [ j , d ]( const node_type & n ) -> std::optional< V > {
                  return( V( n.k > j ? d : std::max( d , 0L ) ) );
                  } , d > 0 ? ADS::mod::effect::up
                            : ADS::mod::effect::down } );
  ev.push_back( BBNodesUpdated< node_type >{ [ this ]( node_type & n ) {
                 n.profit = 0;
                 for( const Taken * c = n.taken.get() ; c ;
                      c = c->prev.get() )
                  n.profit += p[ c->item ];
                 } } );
  p[ j ] = pj;
  detail::bb_tell( f_sub , ev );
  if( ! returned )
   ev.clear();
  return( ev );
  }

 /// k random changes of the data, with their events: a capacity lowered
 /// by up to 5% (raised, with explicit_children), or the profit of a
 /// random item drawn in its range
 std::vector< Modification > random_changes( std::mt19937_64 & gen ,
                                             std::size_t k ) {
  std::vector< Modification > ev;
  for( std::size_t i = 0 ; i < k ; ++i ) {
   std::vector< Modification > e;
   const auto kind = random_below( gen , explicit_children ? 3 : 2 );
   if( kind == 1 ) {
    const std::size_t j = std::size_t( random_below( gen , p.size() ) );
    const auto [ lo , hi ] = profit_range( j );
    e = set_profit( j , lo + long( random_below( gen ,
                                       std::uint64_t( hi - lo + 1 ) ) ) );
    }
   else {
    const long d = 1 + long( random_below( gen ,
                                std::uint64_t( std::max( cap / 20 , 1L ) ) ) );
    e = set_capacity( kind == 0 ? std::max( cap - d , 0L ) : cap + d );
    }
   std::move( e.begin() , e.end() , std::back_inserter( ev ) );
   }
  return( ev );
  }

 // the instance h (from 1) of a file of the instances of Pisinger
 // (knapPI_<type>_<n>_<R>.csv: for each one its name ending with _<h>, the
 // lines "n", "c", "z" and "time", the items "<i>,<p>,<w>,<x>" and a line
 // of dashes), with the items sorted by decreasing ratio, the larger profit
 // first on ties (then the file order); if z is not null, *z is the
 // optimum that the file gives; throws std::runtime_error if the file or
 // the instance cannot be read
 static BasicKnapsack pisinger( const std::string & file , std::size_t h ,
                                long * z = nullptr ) {
  std::ifstream in( file );
  if( ! in )
   throw( std::runtime_error( "BasicKnapsack::pisinger: cannot read " +
                              file ) );
  const std::string tag = "_" + std::to_string( h );
  std::string line;
  while( std::getline( in , line ) ) {
   if( ! line.empty() && ( line.back() == '\r' ) )
    line.pop_back();
   if( ( line.size() <= tag.size() ) ||
       ( line.compare( line.size() - tag.size() , tag.size() , tag ) != 0 ) ||
       ( line.find( ',' ) != std::string::npos ) )
    continue;
   long n = -1 , c = -1 , zz = -1;
   std::vector< std::pair< long , long > > it;
   while( std::getline( in , line ) && ( line.rfind( "---" , 0 ) != 0 ) ) {
    if( line.rfind( "n " , 0 ) == 0 )
     n = std::stol( line.substr( 2 ) );
    else
     if( line.rfind( "c " , 0 ) == 0 )
      c = std::stol( line.substr( 2 ) );
     else
      if( line.rfind( "z " , 0 ) == 0 )
       zz = std::stol( line.substr( 2 ) );
      else
       if( line.find( ',' ) != std::string::npos ) {
        const std::size_t a = line.find( ',' ) ,
                          b = line.find( ',' , a + 1 );
        it.emplace_back( std::stol( line.substr( a + 1 , b - a - 1 ) ) ,
                         std::stol( line.substr( b + 1 ) ) );
        }
    }
   if( ( n < 0 ) || ( c < 0 ) || ( long( it.size() ) != n ) )
    throw( std::runtime_error( "BasicKnapsack::pisinger: bad instance " +
                               std::to_string( h ) + " in " + file ) );
   std::stable_sort( it.begin() , it.end() ,
                     []( const auto & a , const auto & b ) {
                      const long l = a.first * b.second ,
                                 r = b.first * a.second;
                      return( l != r ? l > r : a.first > b.first );
                      } );
   BasicKnapsack kp;
   for( const auto & [ pi , wi ] : it ) {
    kp.p.push_back( pi );
    kp.w.push_back( wi );
    }
   kp.cap = c;
   if( z )
    *z = zz;
   return( kp );
   }
  throw( std::runtime_error( "BasicKnapsack::pisinger: no instance " +
                             std::to_string( h ) + " in " + file ) );
  }

 // true if n is a node of value v: its items taken are among those
 // fixed, in decreasing order along the chain, and its greedy completion
 // fits and gives v
 bool check( const node_type & n , V v ) const {
  long wt = 0 , pt = 0;
  std::size_t last = n.k;
  for( const Taken * c = n.taken.get() ; c ; c = c->prev.get() ) {
   if( c->item >= last )
    return( false );
   last = c->item;
   wt += w[ last ];
   pt += p[ last ];
   }
  return( ( wt == n.weight ) && ( pt == n.profit ) && ( wt <= cap ) &&
          ( V( greedy( n ) ) == v ) );
  }

 public:

 /// the events of the problem, which set_capacity() and set_profit() also
 /// tell to the observers of subject()
 using modifications = BBModifications< node_type , V >;

 /// the subject of the policy Obs of ADS [see ADS::mod::SubjectMember]
 using Subject = typename ADS::mod::SubjectMember< Obs ,
                                                   modifications >::Subject;

 /// the subject, to attach the observers (e.g., an incremental search)
 [[nodiscard]] Subject & subject( void ) noexcept {
  return( f_sub.subject() );
  }

 private:

 ADS_NO_UNIQUE_ADDRESS ADS::mod::SubjectMember< Obs , modifications > f_sub;

 };  // end( struct( BasicKnapsack ) )

/*--------------------------------------------------------------------------*/
/// the 0-1 knapsack with values of type double

using Knapsack = BasicKnapsack<>;

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Knapsack */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File Knapsack.h ---------------------------*/
/*--------------------------------------------------------------------------*/
