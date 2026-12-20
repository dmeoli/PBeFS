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
 * With a bound other than Bound::coloring, a node is bounded by a pruned set
 * instead: the first z - |C| classes of the greedy coloring, z being the
 * incumbent of cutoff( z ), which cannot improve z, enlarged with vertices of
 * the branching set B left by the recoloring and the infra-chromatic
 * triplets of San Segundo et al. (2015, 2016), by the conflicts of the unit
 * propagation of the partial maximum satisfiability problem of the classes
 * (IncMaxCLQ of Li et al. (2013), MoMC of Li et al. (2017)), or by the
 * conflicts of the failed literals of whole independent sets of B (or of
 * single vertices, whichever leaves fewer colors in B) and the filtering of
 * the partite nodes of CliSAT, by San Segundo et al. (2023);
 * the children are then those of B, in the order of the numbering. The
 * numbering Order::color_sort is the COLOR-SORT of CliSAT. With start, the
 * searches start from a clique found by a local search at the evaluation of
 * the root.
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

 /// the graph with the vertices renumbered by independent sets: the first
 /// a maximum independent set of the graph, the second one of the graph
 /// left, and so on, the vertices of a set by decreasing degree (the lower
 /// number first on ties), each set found by an exact search that stops
 /// after budget nodes with the largest set met (the COLOR-SORT of CliSAT);
 /// order[ i ] is the old number of the vertex i
 BitGraph by_color_sort( std::vector< std::size_t > & order ,
                         std::size_t budget = 10000 ) const;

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

namespace detail {

 /// a largest independent set of the vertices s of g, by a depth-first
 /// search with the bound of a greedy coloring of the complement, stopped
 /// after budget nodes with the largest set met
 inline std::vector< std::uint32_t > max_independent( const BitGraph & g ,
                                                      const BitSet & s ,
                                                      std::size_t budget ) {
  std::vector< std::uint32_t > best , cur;
  std::size_t nodes = 0;
  const auto rec = [ & ]( auto & self , BitSet p ) -> void {
   if( cur.size() > best.size() )
    best = cur;
   if( ( nodes++ >= budget ) || p.empty() )
    return;
   // classes of vertices pairwise adjacent in g, i.e., independent in the
   // complement, each bounding by one the set built from it
   std::vector< std::uint32_t > ord , col;
   BitSet left = p;
   for( std::uint32_t c = 1 ; ! left.empty() ; ++c ) {
    BitSet q = left;
    while( ! q.empty() ) {
     const std::size_t v = q.first();
     q.reset( v );
     left.reset( v );
     q &= g.adj[ v ];
     ord.push_back( std::uint32_t( v ) );
     col.push_back( c );
     }
    }
   for( std::size_t i = ord.size() ; i-- > 0 ; ) {
    if( cur.size() + col[ i ] <= best.size() )
     return;
    const std::uint32_t v = ord[ i ];
    BitSet q = p;
    q.remove( g.adj[ v ] );
    q.reset( v );
    cur.push_back( v );
    self( self , q );
    cur.pop_back();
    p.reset( v );
    if( nodes >= budget )
     return;
    }
   };
  rec( rec , s );
  if( best.empty() && ! s.empty() )
   best.push_back( std::uint32_t( s.first() ) );
  return( best );
  }

 /// the soft clauses of the partial maximum satisfiability problem of a
 /// colored subproblem of the maximum clique: a clause per color class,
 /// satisfied by one of its vertices, two vertices that are not adjacent
 /// being exclusive (the hard clauses); a conflict, i.e., a set of clauses
 /// of which at most all but one can be satisfied, is relaxed by giving
 /// each of its clauses a new literal, the literals of a conflict being
 /// exclusive among them and compatible with every vertex (the transformed
 /// graph of a conflict), so that the conflicts found one after the other
 /// make a proper set, each lowering by one the bound of the colors
 struct CliqueClauses {

  static constexpr std::size_t none = std::size_t( -1 );

  const BitGraph * g = nullptr;
  std::vector< BitSet > cl;                    ///< the vertices of each
  std::vector< std::vector< std::uint32_t > > z;  ///< ... and its conflicts
  std::uint32_t conflicts = 0;                 ///< the conflicts relaxed

  /// a new clause of the vertices s, its index
  std::size_t add( BitSet s ) {
   cl.push_back( std::move( s ) );
   z.emplace_back();
   return( cl.size() - 1 );
   }

  /// relaxes the conflict of the clauses c
  void relax( const std::vector< std::size_t > & c ) {
   ++conflicts;
   for( const auto i : c )
    z[ i ].push_back( conflicts );
   }

  /// the unit propagation from the vertex v set true, v being of the clause
  /// own (none if of no clause): true if a clause becomes empty, the clauses
  /// with a literal set true and the empty one being then in why
  bool propagate( std::size_t v , std::size_t own ,
                  std::vector< std::size_t > & why ) const {
   const std::size_t m = cl.size();
   std::vector< BitSet > live = cl;
   std::vector< std::vector< std::uint32_t > > lz = z;
   std::vector< char > sat( m , 0 );
   const auto take = [ & ]( std::size_t u ) {
    for( std::size_t i = 0 ; i < m ; ++i )
     if( ! sat[ i ] )
      live[ i ] &= g->adj[ u ];
    };
   if( own != none )
    sat[ own ] = 1;
   take( v );
   for( ; ; ) {
    std::size_t unit = none;
    for( std::size_t i = 0 ; i < m ; ++i ) {
     if( sat[ i ] )
      continue;
     const std::size_t k = live[ i ].count() + lz[ i ].size();
     if( k == 0 ) {
      why.clear();
      for( std::size_t j = 0 ; j < m ; ++j )
       if( sat[ j ] && ( j != own ) )
        why.push_back( j );
      if( own != none )
       why.push_back( own );
      why.push_back( i );
      return( true );
      }
     if( ( k == 1 ) && ( unit == none ) )
      unit = i;
     }
    if( unit == none )
     return( false );
    sat[ unit ] = 1;
    if( ! live[ unit ].empty() )
     take( live[ unit ].first() );
    else {                              // a literal of a conflict, which
     const std::uint32_t c = lz[ unit ][ 0 ];     // excludes its others
     for( std::size_t i = 0 ; i < m ; ++i )
      if( ! sat[ i ] )
       std::erase( lz[ i ] , c );
     }
    }
   }

  };  // end( struct( CliqueClauses ) )

 /// a clique of g: the greedy clique of the vertices in their order,
 /// improved by a local search of at most moves moves, each of which adds a
 /// vertex adjacent to all those of the clique, replaces one vertex of the
 /// clique with two adjacent vertices adjacent to all the others (a
 /// (1,2)-swap), or else, on the plateau, replaces one vertex with a vertex
 /// adjacent to all the others, drawn by the seed, the vertex removed not
 /// coming back for a few moves; the largest clique met
 inline std::vector< std::uint32_t > local_clique( const BitGraph & g ,
                                                   std::size_t moves ,
                                                   std::uint64_t seed ) {
  std::vector< std::uint32_t > k , best;
  BitSet in( g.n );
  for( std::size_t v = 0 ; v < g.n ; ++v )
   if( g.adj[ v ].count_and( in ) == k.size() ) {
    k.push_back( std::uint32_t( v ) );
    in.set( v );
    }
  best = k;
  std::mt19937_64 gen( seed );
  std::vector< std::size_t > tabu( g.n , 0 );
  const std::size_t tenure = 7;
  for( std::size_t t = 1 ; t <= moves ; ++t ) {
   // the vertices out of k adjacent to all of k, and those adjacent to all
   // of k but one, by the vertex of k they miss
   std::vector< std::uint32_t > free;
   std::vector< std::pair< std::uint32_t , std::uint32_t > > one;
   for( std::size_t v = 0 ; v < g.n ; ++v ) {
    if( in.test( v ) )
     continue;
    const std::size_t c = g.adj[ v ].count_and( in );
    if( c == k.size() )
     free.push_back( std::uint32_t( v ) );
    else
     if( c + 1 == k.size() ) {
      BitSet miss = in;
      miss.remove( g.adj[ v ] );
      one.emplace_back( std::uint32_t( miss.first() ) , std::uint32_t( v ) );
      }
    }
   if( ! free.empty() ) {
    const auto v = free[ std::size_t( random_below( gen , free.size() ) ) ];
    k.push_back( v );
    in.set( v );
    }
   else {
    bool swapped = false;
    for( std::size_t a = 0 ; ( a < one.size() ) && ! swapped ; ++a )
     for( std::size_t b = a + 1 ; b < one.size() ; ++b )
      if( ( one[ a ].first == one[ b ].first ) &&
          g.edge( one[ a ].second , one[ b ].second ) ) {
       const std::uint32_t u = one[ a ].first;
       std::erase( k , u );
       in.reset( u );
       tabu[ u ] = t + tenure;
       for( const auto x : { one[ a ].second , one[ b ].second } ) {
        k.push_back( x );
        in.set( x );
        }
       swapped = true;
       break;
       }
    if( ! swapped ) {
     std::erase_if( one , [ & ]( const auto & e ) {
      return( tabu[ e.second ] > t );
      } );
     if( one.empty() )
      break;
     const auto [ u , x ] =
      one[ std::size_t( random_below( gen , one.size() ) ) ];
     std::erase( k , u );
     in.reset( u );
     tabu[ u ] = t + tenure;
     k.push_back( x );
     in.set( x );
     }
    }
   if( k.size() > best.size() )
    best = k;
   }
  std::sort( best.begin() , best.end() );
  return( best );
  }

}  // end( namespace detail )

/*--------------------------------------------------------------------------*/

inline BitGraph BitGraph::by_color_sort( std::vector< std::size_t > & order ,
                                         std::size_t budget ) const {
 order.clear();
 BitSet left( n );
 for( std::size_t v = 0 ; v < n ; ++v )
  left.set( v );
 while( ! left.empty() ) {
  auto is = detail::max_independent( *this , left , budget );
  std::stable_sort( is.begin() , is.end() ,
                    [ & ]( std::uint32_t a , std::uint32_t b ) {
                     return( ( degree( a ) > degree( b ) ) ||
                             ( ( degree( a ) == degree( b ) ) && ( a < b ) ) );
                     } );
  for( const auto v : is ) {
   order.push_back( v );
   left.reset( v );
   }
  }
 return( renumbered( order ) );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS BasicMaxClique --------------------------*/
/*--------------------------------------------------------------------------*/
/// the maximum clique of a graph, by the bound of a greedy coloring, or of
/// a partial coloring enlarged by the infra-chromatic or the partial
/// maximum satisfiability reasoning [see Bound]; the events of
/// remove_edge() are also told to the observers of subject(), a subject of
/// the policy Obs of ADS (none with ADS::NoObservers, the default, at no
/// cost)

template< class Obs = ADS::NoObservers >
struct BasicMaxClique {

 using value_type = int;          ///< the type of the values

 /// the initial numbering of the vertices, by decreasing degree, by
 /// decreasing degree and then sum of the degrees of the neighbors, in the
 /// smallest-last order of least width, or by maximum independent sets
 /// [see BitGraph]
 enum class Order { degree , degree_sum , min_width , color_sort };

 /// the bound of a node [see evaluate( n , z )]: the greedy coloring of all
 /// the candidates; or a pruned set, the first classes of the coloring that
 /// cannot improve the incumbent, enlarged with candidates by the
 /// recoloring and the infra-chromatic triplets, by the conflicts of the
 /// unit propagation, or by the conflicts of the failed literals of whole
 /// independent sets or of single vertices and the filtering of the partite
 /// nodes
 enum class Bound { coloring , infra_chromatic , maxsat , clisat };

 /// a clique, the vertices that extend it, and their coloring once the
 /// node is evaluated, of which only the vertices that give the children
 /// are kept (skip is then 0)
 struct node_type {
  std::vector< std::uint32_t > clique;   ///< the vertices of C
  BitSet p;                              ///< the candidates P
  std::vector< std::uint32_t > order;    ///< P in the order of coloring
  std::vector< std::uint32_t > color;    ///< ... and their colors
  std::uint32_t skip = 0;                ///< the first ones, not children
  std::vector< std::uint32_t > found;    ///< a larger clique, if found
  };

 static constexpr Sense sense = Sense::maximize;

 std::vector< std::size_t > label; ///< the number of each vertex in the file
 BitGraph g;                       ///< the graph, renumbered
 bool renumber = false;            ///< the repair of the coloring of MCS
 bool strict_children = false;     ///< the clique of a node is a child too
 Bound bound = Bound::coloring;    ///< the bound of the nodes
 bool start = false;               ///< an initial clique at the root
 std::size_t start_moves = 1000;   ///< ... the moves of its local search
 std::uint64_t start_seed = 1;     ///< ... and its seed

 BasicMaxClique( void ) = default;

 /// the problem of the graph h, renumbered in the order o
 explicit BasicMaxClique( const BitGraph & h , Order o = Order::degree )
  : g( o == Order::min_width ? h.by_min_width( label ) :
       o == Order::degree_sum ? h.by_degree_sum( label ) :
       o == Order::color_sort ? h.by_color_sort( label ) :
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
 /// order of their entry. With a bound other than Bound::coloring (and
 /// without strict_children, whose children must cover the cliques that
 /// cannot improve z too), the node is bounded by its pruned set instead
 /// [see pruned_set()]. With start (and without strict_children), the
 /// evaluation of the root finds a clique by detail::local_clique() with
 /// start_moves and start_seed, kept in found, whose size is then its
 /// feasible value if larger, so that every search starts from it as from
 /// any other feasible value [see solution()]
 BasicEvaluation< int > evaluate( node_type & n , int z ) const {
  if( ! check( n ) ) {
   BasicEvaluation< int > e;
   e.infeasible = true;
   return( e );
   }
  n.order.clear();
  n.color.clear();
  n.skip = 0;
  auto e = evaluated( n , z );
  // the first ones are not children: dropped, as the capacity left, since
  // a node may be kept while its children are taken one at a time
  n.order.erase( n.order.begin() , n.order.begin() + n.skip );
  n.color.erase( n.color.begin() , n.color.begin() + n.skip );
  n.order.shrink_to_fit();
  n.color.shrink_to_fit();
  n.skip = 0;
  if( start && ! strict_children && n.clique.empty() && ! n.p.empty() ) {
   n.found = detail::local_clique( g , start_moves , start_seed );
   e.feasible = std::max( *e.feasible , int( n.found.size() ) );
   }
  return( e );
  }

 /// the clique of the feasible value of an evaluated node: the larger
 /// clique found by its evaluation, if any, else its own
 const std::vector< std::uint32_t > & solution( const node_type & n ) const {
  return( n.found.size() > n.clique.size() ? n.found : n.clique );
  }

 private:

 BasicEvaluation< int > evaluated( node_type & n , int z ) const {
  if( ( bound != Bound::coloring ) && ! strict_children )
   return( pruned_set( n , z ) );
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

 public:

 /// the children of an evaluated node, the last colored first; the cursor
 /// refers to the node, which must outlive it
 struct Cursor {
  const BasicMaxClique * mc;
  const node_type * n;
  BitSet p;
  std::size_t k;
  bool stop;
  std::optional< BBChild< node_type , int > > next( void ) {
   if( k == n->skip ) {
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
  const BasicMaxClique * mc;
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

 /// the clique of the feasible value of a node [see solution()], numbered
 /// as in the file (from 0)
 std::vector< std::size_t > vertices( const node_type & n ) const {
  std::vector< std::size_t > v;
  for( const auto x : solution( n ) )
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
 /// v, none if there is no such edge; it is built only if returned or
 /// wanted by an observer of subject(), and the vector is empty unless
 /// returned
 std::vector< Modification > remove_edge( std::size_t u , std::size_t v ,
                                          bool returned = true ) {
  std::vector< Modification > ev;
  if( ( u == v ) || ! g.edge( u , v ) )
   return( ev );
  g.adj[ u ].reset( v );
  g.adj[ v ].reset( u );
  if( ! ( returned ||
          f_sub.template wants< BBRegionRestricted< node_type , int > >() ) )
   return( ev );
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
  detail::bb_tell( f_sub , ev );
  if( ! returned )
   ev.clear();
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

 // the bound of the pruned set: with kappa = max( z - |C| , 0 ), the first
 // kappa classes of the greedy coloring of P, its vertices taken in their
 // order, hold no clique that improves z with C, and nor do they when the
 // procedure of the bound has moved into them, or into new clauses of a
 // proper set of conflicts, vertices of the branching set B, the vertices
 // of P left; the children are those of B, in their order, the child of b
 // having the estimate |C| + min( kappa + 1 + s , k ), s being the colors
 // of the first-fit coloring of B, in its order, before b, and k the colors
 // of the greedy coloring of the whole P (and kappa + 1 when P is
 // ( kappa + 1 )-partite), and the node the bound |C| + min( kappa + s' , k ),
 // s' being all the colors of that of B
 BasicEvaluation< int > pruned_set( node_type & n , int z ) const {
  const std::size_t c = n.clique.size();
  const std::size_t kappa0 = std::size_t( std::max( z - int( c ) , 0 ) );
  detail::CliqueClauses cc;
  cc.g = & g;
  BitSet b = n.p;
  while( ( ! b.empty() ) && ( cc.cl.size() < kappa0 ) ) {
   BitSet q = b , k( g.n );
   while( ! q.empty() ) {
    const std::size_t v = q.first();
    q.reset( v );
    b.reset( v );
    k.set( v );
    q.remove( g.adj[ v ] );
    }
   cc.add( std::move( k ) );
   }
  const std::size_t kappa = cc.cl.size();
  std::size_t cap = kappa;              // the colors of the whole coloring
  for( BitSet left = b ; ! left.empty() ; ++cap )
   for( BitSet q = left ; ! q.empty() ; ) {
    const std::size_t v = q.first();
    q.reset( v );
    left.reset( v );
    q.remove( g.adj[ v ] );
    }
  if( ! b.empty() )
   switch( bound ) {
    case( Bound::infra_chromatic ): infra_chromatic( cc , b ); break;
    case( Bound::maxsat ): unit_conflicts( cc , b ); break;
    default: cap = std::min( cap , clisat( n , cc , b ) );
    }
  BitSet u = n.p;
  u.remove( b );
  u.for_each( [ & ]( std::size_t v ) {
   n.order.push_back( std::uint32_t( v ) );
   n.color.push_back( 0 );
   } );
  n.skip = std::uint32_t( n.order.size() );
  std::vector< BitSet > seq;            // the first-fit coloring of B
  std::size_t top = 0;                  // ... its colors so far
  b.for_each( [ & ]( std::size_t v ) {
   n.order.push_back( std::uint32_t( v ) );
   n.color.push_back( std::uint32_t( std::min( kappa + top + 1 , cap ) ) );
   std::size_t i = 0;
   while( ( i < seq.size() ) && seq[ i ].intersects( g.adj[ v ] ) )
    ++i;
   if( i == seq.size() )
    seq.emplace_back( g.n );
   seq[ i ].set( v );
   top = std::max( top , i + 1 );
   } );
  BasicEvaluation< int > e;
  e.bound = int( c + std::min( kappa + top , cap ) );
  e.feasible = int( c );
  return( e );
  }

 // the vertices of b moved into the classes of cc by the recoloring and
 // the infra-chromatic triplets of San Segundo et al. (2016, Algorithm 8),
 // in their order: v joins a class with no neighbor of v; or, if a class k1
 // holds a single neighbor w of v, w moves to a class k2 with no neighbor
 // of w and v takes its place, or, if every vertex of k2 adjacent to w is
 // not adjacent to v, the classes k1 and k2 and v are an inconsistent
 // triplet (no triangle), and k1 and k2 take part in no other inference
 void infra_chromatic( detail::CliqueClauses & cc , BitSet & b ) const {
  const std::size_t kappa = cc.cl.size();
  std::vector< char > f( kappa , 0 );          // the forbidden classes
  const auto filter = [ & ]( std::size_t v ) {
   for( std::size_t k1 = 0 ; k1 < kappa ; ++k1 ) {
    if( f[ k1 ] )
     continue;
    const std::size_t a = cc.cl[ k1 ].count_and( g.adj[ v ] );
    if( a == 0 ) {
     cc.cl[ k1 ].set( v );
     return( true );
     }
    if( a > 1 )
     continue;
    BitSet t = cc.cl[ k1 ];
    t &= g.adj[ v ];
    const std::size_t w = t.first();
    for( std::size_t k2 = 0 ; k2 < kappa ; ++k2 ) {
     if( ( k2 == k1 ) || f[ k2 ] )
      continue;
     if( ! cc.cl[ k2 ].intersects( g.adj[ w ] ) ) {
      cc.cl[ k1 ].reset( w );
      cc.cl[ k1 ].set( v );
      cc.cl[ k2 ].set( w );
      return( true );
      }
     BitSet x = cc.cl[ k2 ];
     x &= g.adj[ w ];
     if( ! x.intersects( g.adj[ v ] ) ) {
      f[ k1 ] = f[ k2 ] = 1;
      return( true );
      }
     }
    }
   return( false );
   };
  const BitSet todo = b;
  todo.for_each( [ & ]( std::size_t v ) {
   if( filter( v ) )
    b.reset( v );
   } );
  }

 // the vertices of b moved into new clauses of cc, in their order, when
 // the unit propagation from v set true meets a conflict on the clauses of
 // cc relaxed by the conflicts found before (as in IncMaxCLQ and MoMC)
 void unit_conflicts( detail::CliqueClauses & cc , BitSet & b ) const {
  std::vector< std::size_t > why;
  const BitSet todo = b;
  todo.for_each( [ & ]( std::size_t v ) {
   if( ! cc.propagate( v , detail::CliqueClauses::none , why ) )
    return;
   BitSet s( g.n );
   s.set( v );
   why.push_back( cc.add( std::move( s ) ) );
   cc.relax( why );
   b.reset( v );
   } );
  }

 // the procedures of CliSAT on b: if b is an independent set, P is
 // ( kappa + 1 )-partite and a vertex whose literal
 // fails (the unit propagation from it meets a conflict on the kappa + 1
 // classes) is in no clique of kappa + 1 vertices, so it leaves P (those of
 // b first, then those of the classes, each in its order), and the node is
 // fathomed when a class is left empty (FiltSAT); otherwise, SATCOL [see
 // satcol()] and the failed literals of single vertices [see
 // unit_conflicts()] are both applied, each to its own copy of cc and b,
 // and the one whose b has fewer colors in the first-fit coloring (then
 // fewer vertices; the failed literals on ties) is kept, so that the bound
 // is never above that of Bound::maxsat; the bound of the colors of P,
 // kappa + 1 if partite
 std::size_t clisat( node_type & n , detail::CliqueClauses & cc ,
                     BitSet & b ) const {
  const std::size_t kappa = cc.cl.size();
  bool partite = true;
  b.for_each( [ & ]( std::size_t v ) {
   partite = partite && ! b.intersects( g.adj[ v ] );
   } );
  if( partite ) {
   std::vector< std::size_t > why;
   const std::size_t last = cc.add( b );
   std::vector< std::pair< std::size_t , std::size_t > > seq;
   for( std::size_t i = 0 ; i <= kappa ; ++i ) {
    const std::size_t k = ( i == 0 ) ? last : i - 1;
    cc.cl[ k ].for_each( [ & ]( std::size_t v ) {
     seq.emplace_back( v , k );
     } );
    }
   for( const auto & [ v , k ] : seq )
    if( cc.propagate( v , k , why ) ) {
     cc.cl[ k ].reset( v );
     n.p.reset( v );
     if( cc.cl[ k ].empty() ) {
      b = BitSet( g.n );
      return( kappa );
      }
     }
   b = cc.cl[ last ];
   return( kappa + 1 );
   }
  detail::CliqueClauses sc = cc;
  BitSet sb = b;
  satcol( sc , sb );
  unit_conflicts( cc , b );
  const std::size_t cs = first_fit_colors( sb ) , cu = first_fit_colors( b );
  if( ( cs < cu ) || ( ( cs == cu ) && ( sb.count() < b.count() ) ) ) {
   cc = std::move( sc );
   b = std::move( sb );
   }
  return( std::size_t( -1 ) );
  }

 // the independent sets of b built greedily in its order moved into new
 // clauses of cc one at a time while all their literals fail, the union of
 // their conflicts and the new clause relaxed as one conflict (SATCOL)
 void satcol( detail::CliqueClauses & cc , BitSet & b ) const {
  std::vector< std::size_t > why , all;
  while( ! b.empty() ) {
   BitSet q = b , is( g.n );
   while( ! q.empty() ) {
    const std::size_t v = q.first();
    q.reset( v );
    is.set( v );
    q.remove( g.adj[ v ] );
    }
   bool failed = true;
   all.clear();
   for( BitSet t = is ; failed && ! t.empty() ; ) {
    const std::size_t v = t.first();
    t.reset( v );
    failed = cc.propagate( v , detail::CliqueClauses::none , why );
    if( failed )
     all.insert( all.end() , why.begin() , why.end() );
    }
   if( ! failed )
    break;
   std::sort( all.begin() , all.end() );
   all.erase( std::unique( all.begin() , all.end() ) , all.end() );
   all.push_back( cc.add( is ) );
   cc.relax( all );
   b.remove( is );
   }
  }

 // the colors of the first-fit coloring of b, its vertices in their order
 std::size_t first_fit_colors( const BitSet & b ) const {
  std::vector< BitSet > seq;
  b.for_each( [ & ]( std::size_t v ) {
   std::size_t i = 0;
   while( ( i < seq.size() ) && seq[ i ].intersects( g.adj[ v ] ) )
    ++i;
   if( i == seq.size() )
    seq.emplace_back( g.n );
   seq[ i ].set( v );
   } );
  return( seq.size() );
  }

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

 public:

 /// the events of the problem, which remove_edge() also tells to the
 /// observers of subject()
 using modifications = BBModifications< node_type , int >;

 /// the subject of the policy Obs of ADS [see ADS::mod::SubjectMember]
 using Subject = typename ADS::mod::SubjectMember< Obs ,
                                                   modifications >::Subject;

 /// the subject, to attach the observers (e.g., an incremental search)
 [[nodiscard]] Subject & subject( void ) noexcept {
  return( f_sub.subject() );
  }

 private:

 ADS_NO_UNIQUE_ADDRESS ADS::mod::SubjectMember< Obs , modifications > f_sub;

 };  // end( struct( BasicMaxClique ) )

/// the problem with no subject, as most callers use it

using MaxClique = BasicMaxClique<>;

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_MaxClique */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File MaxClique.h --------------------------*/
/*--------------------------------------------------------------------------*/
