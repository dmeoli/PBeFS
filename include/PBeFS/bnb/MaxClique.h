/*--------------------------------------------------------------------------*/
/*---------------------------- File MaxClique.h ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for MaxClique, the maximum clique of an undirected graph as a
 * problem of the Branch-and-Bound (B&B), with the bound of a greedy
 * coloring computed on bitsets as in the algorithm of Tomita and Kameda
 * (2007) and in BBMC of San Segundo et al. (2011), and a reader of the
 * graphs of the second DIMACS challenge. It is an example of the B&B
 * layer, outside the engine.
 *
 * The vertices are numbered by decreasing degree (the lower number first on
 * ties), by decreasing degree and then sum of the degrees of the neighbors,
 * or in the smallest-last order of least width, i.e., the three styles of
 * the study of Prosser (2012), and a node is a clique \f$ C \f$ with the
 * set \f$ P \f$ of the
 * vertices adjacent to all those of \f$ C \f$. Its evaluation colors
 * \f$ P \f$ greedily, a color class at a time, each taking the vertices of
 * \f$ P \f$ in their order that are not adjacent to those already in the
 * class; with \f$ k \f$ colors, \f$ |C| + k \f$ bounds the cliques of the
 * node, and \f$ |C| \f$ is a feasible value. The children are made in the
 * reverse order of the coloring: the child of the vertex \f$ v \f$ of
 * color \f$ c \f$ adds \f$ v \f$ to \f$ C \f$, restricts \f$ P \f$ to the
 * neighbors of \f$ v \f$ that come before it, and has the estimate
 * \f$ |C| + c \f$, so that the estimates do not increase and a search with
 * BBOptions::prune_level stops at the first child pruned. The children come
 * one at a time [see BBCursor], built only when the search asks for them.
 * The children cover the cliques of the node but its own clique
 * \f$ C \f$, whose size its evaluation gives; with strict_children, the
 * last child is \f$ C \f$ alone (with no candidates), so that the
 * children cover all the cliques of the node, which an incremental search
 * needs [see IncrementalBranchAndBound]. remove_edge() removes an edge and
 * returns the typed modification that tells such a search what changed; a
 * node whose vertices are no longer a clique is then found infeasible.
 * With renumber, the coloring is repaired by the Re-NUMBER of MCS (Tomita
 * et al., 2013) against the incumbent that the searches give to the
 * evaluator of each worker by cutoff( z ); with the numbering by degree and
 * without it, the depth-first search with prune_level from the incumbent 0
 * evaluates the nodes of MCSa and BBMC, with it those of MCSb.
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

#ifndef __PBeFS_MaxClique
 #define __PBeFS_MaxClique
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <bit>

#include <cstdint>

#include <fstream>

#include <iterator>

#include <numeric>

#include <optional>

#include <random>

#include <sstream>

#include <stdexcept>

#include <string>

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
/*------------------------------ CLASS BitSet ------------------------------*/
/*--------------------------------------------------------------------------*/
/// a set of the integers below a given size, as words of 64 bits

struct BitSet {

 BitSet( void ) = default;

 explicit BitSet( std::size_t n ) : w( ( n + 63 ) / 64 , 0 ) {}

 void set( std::size_t i ) { w[ i / 64 ] |= std::uint64_t( 1 ) << ( i % 64 ); }

 void reset( std::size_t i ) {
  w[ i / 64 ] &= ~( std::uint64_t( 1 ) << ( i % 64 ) );
  }

 [[nodiscard]] bool test( std::size_t i ) const {
  return( ( w[ i / 64 ] >> ( i % 64 ) ) & 1 );
  }

 [[nodiscard]] bool empty( void ) const {
  for( const auto x : w )
   if( x )
    return( false );
  return( true );
  }

 [[nodiscard]] std::size_t count( void ) const {
  std::size_t c = 0;
  for( const auto x : w )
   c += std::size_t( std::popcount( x ) );
  return( c );
  }

 /// the least element, the size of the universe if none
 [[nodiscard]] std::size_t first( void ) const {
  for( std::size_t j = 0 ; j < w.size() ; ++j )
   if( w[ j ] )
    return( 64 * j + std::size_t( std::countr_zero( w[ j ] ) ) );
  return( 64 * w.size() );
  }

 BitSet & operator&=( const BitSet & o ) {
  for( std::size_t j = 0 ; j < w.size() ; ++j )
   w[ j ] &= o.w[ j ];
  return( *this );
  }

 /// true if this set and o have a common element
 [[nodiscard]] bool intersects( const BitSet & o ) const {
  for( std::size_t j = 0 ; j < w.size() ; ++j )
   if( w[ j ] & o.w[ j ] )
    return( true );
  return( false );
  }

 /// the number of the elements common to this set and o
 [[nodiscard]] std::size_t count_and( const BitSet & o ) const {
  std::size_t c = 0;
  for( std::size_t j = 0 ; j < w.size() ; ++j )
   c += std::size_t( std::popcount( w[ j ] & o.w[ j ] ) );
  return( c );
  }

 /// calls f( i ) for each element i, in increasing order
 template< class F >
 void for_each( F && f ) const {
  for( std::size_t j = 0 ; j < w.size() ; ++j )
   for( std::uint64_t x = w[ j ] ; x ; x &= x - 1 )
    f( 64 * j + std::size_t( std::countr_zero( x ) ) );
  }

 /// removes the elements of o
 void remove( const BitSet & o ) {
  for( std::size_t j = 0 ; j < w.size() ; ++j )
   w[ j ] &= ~o.w[ j ];
  }

 bool operator==( const BitSet & ) const = default;

 std::vector< std::uint64_t > w;      ///< the words

 };  // end( struct( BitSet ) )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS BitGraph ------------------------------*/
/*--------------------------------------------------------------------------*/
/// an undirected graph without loops, as the bitsets of the neighbors

struct BitGraph {

 std::size_t n = 0;                    ///< the vertices
 std::vector< BitSet > adj;            ///< the neighbors of each one

 explicit BitGraph( std::size_t nv = 0 )
  : n( nv ) , adj( nv , BitSet( nv ) ) {}

 void add_edge( std::size_t u , std::size_t v ) {
  if( u == v )
   return;
  adj[ u ].set( v );
  adj[ v ].set( u );
  }

 [[nodiscard]] bool edge( std::size_t u , std::size_t v ) const {
  return( adj[ u ].test( v ) );
  }

 [[nodiscard]] std::size_t degree( std::size_t v ) const {
  return( adj[ v ].count() );
  }

 /// the graph of a file of the DIMACS challenges: lines "p edge n m" (or
 /// "p col n m") and "e u v", the vertices counted from 1; throws
 /// std::runtime_error if it cannot be read
 static BitGraph dimacs( const std::string & file ) {
  std::ifstream in( file );
  if( ! in )
   throw( std::runtime_error( "BitGraph::dimacs: cannot read " + file ) );
  BitGraph g;
  std::string line;
  while( std::getline( in , line ) ) {
   std::istringstream s( line );
   std::string t;
   s >> t;
   if( t == "p" ) {
    std::string kind;
    std::size_t nv , m;
    s >> kind >> nv >> m;
    g = BitGraph( nv );
    }
   else
    if( t == "e" ) {
     std::size_t u , v;
     s >> u >> v;
     if( ( u < 1 ) || ( v < 1 ) || ( u > g.n ) || ( v > g.n ) )
      throw( std::runtime_error( "BitGraph::dimacs: bad edge in " + file ) );
     g.add_edge( u - 1 , v - 1 );
     }
   }
  return( g );
  }

 /// a random graph of n vertices, each edge there with the given percent
 static BitGraph random( std::size_t n , std::size_t pct ,
                         std::uint64_t seed ) {
  std::mt19937_64 gen( seed );
  BitGraph g( n );
  for( std::size_t i = 0 ; i < n ; ++i )
   for( std::size_t j = i + 1 ; j < n ; ++j )
    if( random_below( gen , 100 ) < pct )
     g.add_edge( i , j );
  return( g );
  }

 /// the graph with the vertices renumbered by decreasing degree, the lower
 /// number first on ties; order[ i ] is the old number of the vertex i
 BitGraph by_degree( std::vector< std::size_t > & order ) const {
  order.resize( n );
  std::iota( order.begin() , order.end() , std::size_t( 0 ) );
  std::vector< std::size_t > d( n );
  for( std::size_t v = 0 ; v < n ; ++v )
   d[ v ] = degree( v );
  std::stable_sort( order.begin() , order.end() ,
                    [ & ]( std::size_t a , std::size_t b ) {
                     return( d[ a ] > d[ b ] );
                     } );
  return( renumbered( order ) );
  }

 /// the graph with the vertices renumbered by decreasing degree, then by
 /// decreasing sum of the degrees of their neighbors, the lower number first
 /// on ties; order[ i ] is the old number of the vertex i
 BitGraph by_degree_sum( std::vector< std::size_t > & order ) const {
  order.resize( n );
  std::iota( order.begin() , order.end() , std::size_t( 0 ) );
  std::vector< std::size_t > d( n ) , s( n , 0 );
  for( std::size_t v = 0 ; v < n ; ++v )
   d[ v ] = degree( v );
  for( std::size_t v = 0 ; v < n ; ++v )
   adj[ v ].for_each( [ & ]( std::size_t u ) { s[ v ] += d[ u ]; } );
  std::stable_sort( order.begin() , order.end() ,
                    [ & ]( std::size_t a , std::size_t b ) {
                     return( ( d[ a ] > d[ b ] ) ||
                             ( ( d[ a ] == d[ b ] ) && ( s[ a ] > s[ b ] ) ) );
                     } );
  return( renumbered( order ) );
  }

 /// the graph with the vertices renumbered in the smallest-last order of
 /// least width: the vertex of least degree in the graph left (the lower
 /// number first on ties) is removed until none is left, and the vertices
 /// are numbered in the reverse order of removal; order[ i ] is the old
 /// number of the vertex i
 BitGraph by_min_width( std::vector< std::size_t > & order ) const {
  std::vector< std::size_t > d( n );
  for( std::size_t v = 0 ; v < n ; ++v )
   d[ v ] = degree( v );
  std::vector< char > gone( n , 0 );
  order.assign( n , 0 );
  for( std::size_t r = n ; r-- > 0 ; ) {
   std::size_t v = n;
   for( std::size_t u = 0 ; u < n ; ++u )
    if( ! gone[ u ] && ( ( v == n ) || ( d[ u ] < d[ v ] ) ) )
     v = u;
   gone[ v ] = 1;
   order[ r ] = v;
   adj[ v ].for_each( [ & ]( std::size_t u ) {
    if( ! gone[ u ] )
     --d[ u ];
    } );
   }
  return( renumbered( order ) );
  }

 /// the graph whose vertex i is the vertex order[ i ] of this one
 [[nodiscard]] BitGraph renumbered(
                           const std::vector< std::size_t > & order ) const {
  BitGraph h( n );
  for( std::size_t i = 0 ; i < n ; ++i )
   for( std::size_t j = i + 1 ; j < n ; ++j )
    if( edge( order[ i ] , order[ j ] ) )
     h.add_edge( i , j );
  return( h );
  }

 };  // end( struct( BitGraph ) )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS MaxClique -----------------------------*/
/*--------------------------------------------------------------------------*/
/// the maximum clique of a graph, by the bound of a greedy coloring

struct MaxClique {

 using value_type = int;          ///< the type of the values

 /// the initial numbering of the vertices, by decreasing degree, by
 /// decreasing degree and then sum of the degrees of the neighbors, or in
 /// the smallest-last order of least width [see BitGraph]
 enum class Order { degree , degree_sum , min_width };

 /// a clique, the vertices that extend it, and their coloring once the
 /// node is evaluated
 struct node_type {
  std::vector< std::uint32_t > clique;   ///< the vertices of C
  BitSet p;                              ///< the candidates P
  std::vector< std::uint32_t > order;    ///< P in the order of coloring
  std::vector< std::uint32_t > color;    ///< ... and their colors
  };

 static constexpr Sense sense = Sense::maximize;

 std::vector< std::size_t > label; ///< the number of each vertex in the file
 BitGraph g;                       ///< the graph, renumbered
 bool renumber = false;            ///< the repair of the coloring of MCS
 bool strict_children = false;     ///< the clique of a node is a child too

 MaxClique( void ) = default;

 /// the problem of the graph h, renumbered in the order o
 explicit MaxClique( const BitGraph & h , Order o = Order::degree )
  : g( o == Order::min_width ? h.by_min_width( label ) :
       o == Order::degree_sum ? h.by_degree_sum( label ) :
       h.by_degree( label ) ) {}

 node_type root( void ) const {
  node_type n;
  n.p = BitSet( g.n );
  for( std::size_t v = 0 ; v < g.n ; ++v )
   n.p.set( v );
  return( n );
  }

 /// colors P greedily, the bound being the size of the clique plus the
 /// colors, its size a feasible value; the node is infeasible if C is not
 /// a clique of g, which happens only to a node made before edges were
 /// removed from g (e.g., one kept by an incremental search [see
 /// IncrementalBranchAndBound]); with renumber, the incumbent is taken as 0
 /// [see evaluate( n , z )]
 BasicEvaluation< int > evaluate( node_type & n ) const {
  return( evaluate( n , 0 ) );
  }

 /// colors P greedily, the vertices one at a time in their order, each in
 /// the first class where it has no neighbor; with renumber, a vertex that
 /// opens a class \f$ k > z - |C| \f$, z being the incumbent, is moved to
 /// a class \f$ i < k - 1 \f$ where it has one neighbor w, which moves to
 /// a class \f$ j \f$, \f$ i < j < k \f$, where it has none, if there are
 /// such i and j (the least i, then the least j), and then the class k is
 /// closed (the Re-NUMBER of MCS); the classes keep the vertices in the
 /// order of their entry
 BasicEvaluation< int > evaluate( node_type & n , int z ) const {
  if( ! check( n ) ) {
   BasicEvaluation< int > e;
   e.infeasible = true;
   return( e );
   }
  n.order.clear();
  n.color.clear();
  if( renumber ) {
   const int delta = std::max( z , 0 ) - int( n.clique.size() );
   std::vector< std::vector< std::uint32_t > > cl;   // the classes
   std::vector< BitSet > cb;                         // ... as sets
   n.p.for_each( [ & ]( std::size_t v ) {
    std::size_t k = 0;
    while( ( k < cl.size() ) && cb[ k ].intersects( g.adj[ v ] ) )
     ++k;
    if( k == cl.size() ) {
     cl.emplace_back();
     cb.emplace_back( g.n );
     }
    cl[ k ].push_back( std::uint32_t( v ) );
    cb[ k ].set( v );
    if( ( int( k ) + 1 > delta ) && ( cl[ k ].size() == 1 ) &&
        repair( cl , cb , v , k ) ) {
     cl.pop_back();
     cb.pop_back();
     }
    } );
   for( std::size_t k = 0 ; k < cl.size() ; ++k )
    for( const auto v : cl[ k ] ) {
     n.order.push_back( v );
     n.color.push_back( std::uint32_t( k + 1 ) );
     }
   BasicEvaluation< int > e;
   e.bound = int( n.clique.size() + cl.size() );
   e.feasible = int( n.clique.size() );
   return( e );
   }
  BitSet left = n.p;
  std::uint32_t c = 0;
  while( ! left.empty() ) {
   ++c;
   BitSet q = left;
   while( ! q.empty() ) {
    const std::size_t v = q.first();
    left.reset( v );
    q.reset( v );
    q.remove( g.adj[ v ] );
    n.order.push_back( std::uint32_t( v ) );
    n.color.push_back( c );
    }
   }
  BasicEvaluation< int > e;
  e.bound = int( n.clique.size() + c );
  e.feasible = int( n.clique.size() );
  return( e );
  }

 /// the children of an evaluated node, the last colored first; the cursor
 /// refers to the node, which must outlive it
 struct Cursor {
  const MaxClique * mc;
  const node_type * n;
  BitSet p;
  std::size_t k;
  bool stop;
  std::optional< BBChild< node_type , int > > next( void ) {
   if( k == 0 ) {
    if( ! stop )
     return( std::nullopt );
    stop = false;                       // the clique C alone, last
    node_type c;
    c.clique = n->clique;
    c.p = BitSet( mc->g.n );
    return( BBChild< node_type , int >{ std::move( c ) ,
                                        int( n->clique.size() ) } );
    }
   --k;
   const std::uint32_t v = n->order[ k ];
   node_type c;
   c.clique = n->clique;
   c.clique.push_back( v );
   c.p = p;
   c.p &= mc->g.adj[ v ];
   p.reset( v );
   return( BBChild< node_type , int >{ std::move( c ) ,
                                       int( n->clique.size() +
                                            n->color[ k ] ) } );
   }
  };

 Cursor children( const node_type & n ) const {
  return( Cursor{ this , & n , n.p , n.order.size() ,
                  strict_children && ! n.order.empty() } );
  }

 /// the evaluator of a worker, which colors with the incumbent of
 /// cutoff( z ) [see evaluate( n , z )]
 struct Worker {
  const MaxClique * mc;
  int z = 0;
  void cutoff( int v ) { z = v; }
  BasicEvaluation< int > evaluate( node_type & n ) const {
   return( mc->evaluate( n , z ) );
   }
  Cursor children( const node_type & n ) const {
   return( mc->children( n ) );
   }
  };

 Worker make_worker( unsigned ) const { return( Worker{ this } ); }

 /// the clique of a node, numbered as in the file (from 0)
 std::vector< std::size_t > vertices( const node_type & n ) const {
  std::vector< std::size_t > v;
  for( const auto x : n.clique )
   v.push_back( label.empty() ? x : label[ x ] );
  return( v );
  }

 /// true if the vertices of n make a clique
 bool check( const node_type & n ) const {
  for( std::size_t i = 0 ; i < n.clique.size() ; ++i )
   for( std::size_t j = i + 1 ; j < n.clique.size() ; ++j )
    if( ! g.edge( n.clique[ i ] , n.clique[ j ] ) )
     return( false );
  return( true );
  }

 /// a modification of the problem [see BBModifications.h]
 using Modification = BBModification< node_type , int >;

 /// removes the edge ( u , v ) of g (numbered as in g), returning the event
 /// that tells the change to an incremental search [see
 /// IncrementalBranchAndBound], which needs strict_children: a
 /// restriction of the nodes whose clique and candidates hold both u and
 /// v, none if there is no such edge
 std::vector< Modification > remove_edge( std::size_t u , std::size_t v ) {
  std::vector< Modification > ev;
  if( ( u == v ) || ! g.edge( u , v ) )
   return( ev );
  g.adj[ u ].reset( v );
  g.adj[ v ].reset( u );
  ev.push_back( BBRegionRestricted< node_type , int >{
                 [ u , v ]( const node_type & n ) {
                  const auto in = [ & ]( std::size_t x ) {
                   return( n.p.test( x ) ||
                           ( std::find( n.clique.begin() , n.clique.end() ,
                                        std::uint32_t( x ) ) !=
                             n.clique.end() ) );
                   };
                  return( in( u ) && in( v ) );
                  } } );
  return( ev );
  }

 /// the value of the clique of n in the graph as it is now, if it is
 /// still a clique, e.g., to tell the new value of an incumbent [see
 /// BBIncumbentRevalued]
 std::optional< int > revalue( const node_type & n ) const {
  if( ! check( n ) )
   return( std::nullopt );
  return( int( n.clique.size() ) );
  }

 /// k edges of g removed at random, with their events
 std::vector< Modification > random_changes( std::mt19937_64 & gen ,
                                             std::size_t k ) {
  std::vector< Modification > ev;
  for( std::size_t i = 0 ; ( i < k ) && ( g.n > 1 ) ; ++i )
   for( int t = 0 ; t < 64 ; ++t ) {   // a few draws to meet an edge
    const std::size_t u = std::size_t( random_below( gen , g.n ) );
    const std::size_t v = std::size_t( random_below( gen , g.n ) );
    auto e = remove_edge( u , v );
    if( ! e.empty() ) {
     std::move( e.begin() , e.end() , std::back_inserter( ev ) );
     break;
     }
    }
  return( ev );
  }

 private:

 // moves v, alone in the class k, and its single neighbor w of a class
 // i < k - 1 to the classes i and j, i < j < k, w having no neighbor in j;
 // true if done, the class k being then empty
 bool repair( std::vector< std::vector< std::uint32_t > > & cl ,
              std::vector< BitSet > & cb , std::size_t v ,
              std::size_t k ) const {
  for( std::size_t i = 0 ; i + 1 < k ; ++i ) {
   if( cb[ i ].count_and( g.adj[ v ] ) != 1 )
    continue;
   std::size_t w = g.n;
   for( const auto x : cl[ i ] )
    if( g.adj[ v ].test( x ) )
     w = x;
   for( std::size_t j = i + 1 ; j < k ; ++j )
    if( ! cb[ j ].intersects( g.adj[ w ] ) ) {
     cl[ k ].clear();
     cb[ k ].reset( v );
     std::erase( cl[ i ] , std::uint32_t( w ) );
     cb[ i ].reset( w );
     cl[ i ].push_back( std::uint32_t( v ) );
     cb[ i ].set( v );
     cl[ j ].push_back( std::uint32_t( w ) );
     cb[ j ].set( w );
     return( true );
     }
   }
  return( false );
  }

 };  // end( struct( MaxClique ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_MaxClique */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File MaxClique.h --------------------------*/
/*--------------------------------------------------------------------------*/
