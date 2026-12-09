/*--------------------------------------------------------------------------*/
/*------------------------ File AutoDistribution.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the work distributions of hash-based parallel A* that
 * are built automatically from the structure of a FeatureDomain, and for
 * the estimates of their overheads by which one of them is chosen [see
 * Jinnai and Fukunaga, AAAI 2016 and JAIR 2017].
 *
 * The structure is that of a FeatureModel: a sample of the state space
 * near the root, expanded in the order of A*, which stands for the
 * workload graph of section 5 of the JAIR paper (the states of
 * \f$ f < f^* \f$ and their edges), and, from the moves of the sample, the
 * groups of the features (the atom groups, i.e., the variables of SAS+),
 * the transition graph of each group (its domain transition graph, DTG),
 * the operators, i.e., the sets of features that a move changes, and how
 * often each of them is applied. In the notation HDA*[ hash , abstraction ]
 * of the paper, the distributions built on it are
 *
 * - greedy_abstraction(), HDA*[Z,Afeature/DTGgreedy] (GAZHDA*): each DTG
 *   cut in two halves grown greedily from its node of least degree;
 *
 * - sparsest_cut_abstraction(), HDA*[Z,Afeature/DTGsparsity]
 *   (GRAZHDA* with sparsity): each DTG cut in the two sides of largest
 *   sparsity, or of largest estimated efficiency;
 *
 * - fluency_abstraction(), HDA*[Z,Afeature/DTGfluency] (FAZHDA*): the
 *   groups that the moves change most often ignored, the others cut as in
 *   GAZHDA*;
 *
 * - dynamic_state_abstraction(), HDA*[Z,Astate/SDDdynamic] (DAHDA*): the
 *   AHDA* of Burns et al. with the groups chosen greedily until they hold a
 *   given fraction of the features;
 *
 * - kernel_selection_table() (KZHDA*): the Zobrist table whose key, a
 *   linear map over GF(2) of the features, vanishes on the change vectors
 *   of the most frequent operators, as many as the sample says, of which
 *   Z, AZ, OZ and the cuts of the DTGs are particular cases;
 *
 * - coded_kernel() (CZHDA*): the subspace on which the key vanishes grown
 *   by the exact expectation of the CO and the variance of the loads over
 *   the tables that vanish on it, and the first log2 p rows of the key, which
 *   are the owner for p a power of 2, chosen by conditional expectations;
 *
 * - operator_table(), HDA*[Zoperator] (OZHDA*): Zobrist hashing whose
 *   table is chosen so that the most frequent operators change no bit of
 *   the key, which decides the owner;
 *
 * and auto_distribution() chooses among them (and the ones given by the
 * caller) the one of largest estimated efficiency on the sample. All are
 * TableZobristDistribution [see Distribution.h], so that the key of a
 * successor is computed from that of its parent.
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

#ifndef __PBeFS_AutoDistribution
 #define __PBeFS_AutoDistribution
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <bit>

#include <cmath>

#include <cstddef>

#include <cstdint>

#include <functional>

#include <iterator>

#include <limits>

#include <map>

#include <queue>

#include <stdexcept>

#include <string>

#include <tuple>

#include <unordered_map>

#include <unordered_set>

#include <utility>

#include <vector>

#include "PBeFS/astar/Distribution.h"

#include "PBeFS/astar/Domain.h"

#include "ADS/dictionary/RandomHashing.h"

#include "ADS/mfset/UnionFind.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS DistributionEstimate -----------------------*/
/*--------------------------------------------------------------------------*/
/// the overheads of a distribution estimated on a workload graph
/** With \f$ S_i \f$ the expanded states of the sample that the worker
 * \f$ i \f$ owns, \f$ S \f$ all of them and \f$ c \f$ the cost of sending
 * a node relative to that of generating it [see Jinnai and Fukunaga, JAIR
 * 2017, equations (3) to (6)]:
 *
 * - co, the fraction of the edges ( s , t ), s expanded and t generated,
 *   whose ends have different owners, i.e., the CO measured by HDA* (sent
 *   over generated) on the expansions of the sample; equation (3) counts
 *   instead the undirected edges between states of \f$ f < f^* \f$ only;
 *
 * - lb, \f$ \max_i | S_i | / ( | S | / p ) \f$;
 *
 * - so, \f$ \sum_i ( \max_j | S_j | - | S_i | ) / | S | = \mathrm{lb} - 1
 *   \f$, the expansions that the other workers make while the most loaded
 *   one expands its states, relative to \f$ | S | \f$ (equation (4) of the
 *   paper writes the same sum as \f$ p ( \mathrm{LB} - 1 ) \f$, which is
 *   its value relative to the mean \f$ | S | / p \f$ rather than to
 *   \f$ | S | \f$, and which equation (5) then adds to 1 as a ratio to
 *   the expansions of A*);
 *
 * - efficiency, \f$ 1 / ( ( 1 + c \, \mathrm{co} ) ( 1 + \mathrm{so} ) )
 *   \f$;
 *
 * - sparsity, \f$ \prod_i ( p | S_i | / | S | ) / \mathrm{co} \f$, the
 *   sparsity of the partition with the sizes scaled by \f$ p \f$, so that a
 *   balanced partition has sparsity \f$ 1 / \mathrm{co} \f$ (infinite if no
 *   edge is cut). */

//! [auto-distributions-sig-estimate]
struct DistributionEstimate {

 double co = 0;              ///< the communication overhead
 double lb = 1;              ///< the load balance
 double so = 0;              ///< the search overhead, lb - 1
 double efficiency = 1;      ///< the estimated efficiency
 double sparsity = 0;        ///< the scaled sparsity

 };  // end( struct( DistributionEstimate ) )
//! [auto-distributions-sig-estimate]

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS FeatureGraph ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the transition structure of the features of a sample, without the
/// Domain: the part of a FeatureModel on which the distributions are
/// built, so that their construction is compiled once for all the Domains

class FeatureGraph {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 /// the group of a feature that no move changes
 static constexpr std::uint32_t no_group = 0xFFFFFFFF;

 /// an edge of a DTG, to the feature to, of weight w
 struct Arc {
  std::uint32_t to;
  double w;
  };

 /// an operator: the features that its moves change, sorted, and the
 /// number of its moves in the sample
 struct Operator {
  std::vector< std::uint32_t > features;
  double weight;
  };

/*---------------------------- THE SAMPLE GRAPH ----------------------------*/
 /// the number of expanded states, the first ones of states()

 [[nodiscard]] std::size_t num_expanded( void ) const noexcept {
  return( f_expanded );
  }

 /// the number of states of the sample, expanded or only generated

 [[nodiscard]] std::size_t num_states( void ) const noexcept {
  return( v_soff.empty() ? 0 : v_soff.size() - 1 );
  }

 /// the edges ( s , t ) of the sample, as indices in states(), s expanded

 [[nodiscard]] const std::vector< std::pair< std::uint32_t ,
                                             std::uint32_t > > &
  edges( void ) const noexcept { return( v_edge ); }

/*------------------------------ THE FEATURES ------------------------------*/
 /// the number of features

 [[nodiscard]] std::size_t num_features( void ) const noexcept {
  return( f_n );
  }

 /// the number of groups

 [[nodiscard]] std::size_t num_groups( void ) const noexcept {
  return( v_members.size() );
  }

 /// the group of the feature i, no_group if no move changes it

 [[nodiscard]] std::uint32_t group( std::size_t i ) const noexcept {
  return( v_group[ i ] );
  }

 /// the number of components [see component()]

 [[nodiscard]] std::size_t num_components( void ) const noexcept {
  return( f_ncomp );
  }

 /// the component of the feature i, no_group if no move changes it: its
 /// group if the Domain gives the groups, and otherwise the component of
 /// the graph that joins the deleted and the added feature of each move of
 /// the sample that deletes one feature and adds one, a feature changed by
 /// no such move being in one component with the others of its group that
 /// are changed by none
 /** A move that changes several features of distinct components, e.g.,
  * one that advances several sequences of an alignment, joins them into
  * one group, while its change vector is the sum of one vector per
  * component, which coded_kernel() can propose on its own [see
  * CodedKernelOptions::groups]. */

 [[nodiscard]] std::uint32_t component( std::size_t i ) const noexcept {
  return( v_comp[ i ] );
  }

 /// true if the feature i holds in a state of the sample

 [[nodiscard]] bool seen( std::size_t i ) const noexcept {
  return( v_seen[ i ] );
  }

 /// the number of the expanded states of the sample in which the feature
 /// i holds

 [[nodiscard]] double mass( std::size_t i ) const noexcept {
  return( v_mass[ i ] );
  }

 /// the nodes of the DTG of the group g, increasing: its features that
 /// hold in a state of the sample or that a ground transition of a
 /// FeatureTransitionDomain changes

 [[nodiscard]] const std::vector< std::uint32_t > & members( std::size_t g )
  const noexcept { return( v_members[ g ] ); }

 /// the edges of the DTG of the group of the feature i at i, by
 /// increasing neighbor, each weighing the moves of the sample that cross
 /// it in either direction

 [[nodiscard]] const std::vector< Arc > & arcs( std::size_t i ) const
  noexcept { return( v_adj[ i ] ); }

 /// the edges of the DTG at i, by increasing neighbor, each weighing the
 /// ground operators that realize it in either direction: those of the
 /// Domain if it is a FeatureTransitionDomain, the distinct operators of
 /// the sample otherwise

 [[nodiscard]] const std::vector< Arc > & static_arcs( std::size_t i ) const
  noexcept { return( v_sadj[ i ] ); }

 /// the fluency of the group g: the fraction of the moves of the sample
 /// that change a feature of g

 [[nodiscard]] double fluency( std::size_t g ) const noexcept {
  return( f_moves > 0 ? v_changes[ g ] / f_moves : 0 );
  }

 /// the operators, by decreasing weight (and increasing features on ties)

 [[nodiscard]] const std::vector< Operator > & operators( void ) const
  noexcept { return( v_op ); }

 /// the words of the states of the sample in the groups: words()[ k G + g ]
 /// is the exclusive or of random words of the features of the group g
 /// that hold in the k-th state of the sample, G being num_groups()

 [[nodiscard]] const std::vector< std::uint64_t > & words( void ) const
  noexcept { return( v_word ); }

 /// the features of the k-th state of the sample, increasing

 [[nodiscard]] std::pair< const std::uint32_t * , const std::uint32_t * >
  state_features( std::size_t k ) const noexcept {
  return( std::pair( v_sfeat.data() + v_soff[ k ] ,
                     v_sfeat.data() + v_soff[ k + 1 ] ) );
  }

/*------------------------------- ESTIMATES --------------------------------*/
 /// the overheads among p workers on the sample of Zobrist hashing on the
 /// table r, one entry per feature, with c the cost of sending a node
 /// relative to that of generating it [see DistributionEstimate]
 /** It is FeatureModel::estimate() of TableZobristDistribution( d , r ),
  * computed from the features of the states of the sample without the
  * Domain. */

 [[nodiscard]] DistributionEstimate estimate_table(
  const std::vector< std::uint64_t > & r , unsigned p , double c = 1 ) const
 {
  const std::size_t ns = v_soff.empty() ? 0 : v_soff.size() - 1;
  std::vector< unsigned > own( ns );
  for( std::size_t k = 0 ; k < ns ; ++k ) {
   std::uint64_t z = 0;
   for( auto i = v_soff[ k ] ; i < v_soff[ k + 1 ] ; ++i )
    z ^= r[ v_sfeat[ i ] ];
   own[ k ] = key_owner( std::uint32_t( z >> 32 ) , p );
   }
  return( estimate_owners( own , p , c ) );
  }

/*---------------------- PROTECTED PART OF THE CLASS -----------------------*/

 protected:

 /// constructor, for n features

 explicit FeatureGraph( std::size_t n )
  : f_n( n ) , v_group( n , no_group ) , v_comp( n , no_group ) ,
    v_seen( n , false ) ,
    v_mass( n , 0 ) , v_adj( n ) , v_sadj( n ) {}

 /// the estimate of the owners own[ k ] of the states of the sample among
 /// p workers

 [[nodiscard]] DistributionEstimate estimate_owners(
  const std::vector< unsigned > & own , unsigned p , double c ) const {
  DistributionEstimate e;
  if( ( p == 0 ) || ( f_expanded == 0 ) )
   return( e );
  std::vector< double > load( p , 0 );
  for( std::size_t k = 0 ; k < f_expanded ; ++k )
   load[ own[ k ] ] += 1;
  std::size_t cut = 0;
  for( const auto & [ s , t ] : v_edge )
   if( own[ s ] != own[ t ] )
    ++cut;
  const double mean = double( f_expanded ) / p;
  e.co = v_edge.empty() ? 0 : double( cut ) / double( v_edge.size() );
  e.lb = *std::max_element( load.begin() , load.end() ) / mean;
  e.so = e.lb - 1;
  e.efficiency = 1 / ( ( 1 + c * e.co ) * ( 1 + e.so ) );
  double prod = 1;
  for( double l : load )
   prod *= l / mean;
  e.sparsity = e.co > 0 ? prod / e.co
                        : std::numeric_limits< double >::infinity();
  return( e );
  }

 std::size_t f_n;                                      ///< the features
 std::size_t f_expanded = 0;             ///< the expanded ones
 std::vector< std::pair< std::uint32_t , std::uint32_t > > v_edge;
                                         ///< the edges of the sample
 std::vector< std::uint32_t > v_group;   ///< the group of each feature
 std::vector< std::uint32_t > v_comp;    ///< the component of each one
 std::size_t f_ncomp = 0;                ///< the components
 std::vector< bool > v_seen;             ///< the features of the sample
 std::vector< double > v_mass;           ///< the expanded states of each
                                         ///< feature
 std::vector< std::vector< std::uint32_t > > v_members;
                                         ///< the nodes of each DTG
 std::vector< std::vector< Arc > > v_adj;  ///< the DTG edges at a feature
 std::vector< std::vector< Arc > > v_sadj; ///< the same, static weights
 std::vector< double > v_changes;        ///< the moves changing a group
 double f_moves = 0;                     ///< the moves of the sample
 std::vector< Operator > v_op;           ///< the operators
 std::vector< std::uint64_t > v_word;   ///< the word of each state in
                                         ///< each group
 std::vector< std::uint32_t > v_sfeat;  ///< the features of the states
 std::vector< std::size_t > v_soff;     ///< where those of each start

 };  // end( class( FeatureGraph ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS FeatureModel ---------------------------*/
/*--------------------------------------------------------------------------*/
/// a sample of the state space and the transition structure of the features
/** The sample is built by A* from the initial state, with the Domain's
 * heuristic and the ties broken by larger g, up to a given number of
 * expansions or to the expansion of the first goal, which is in the
 * sample. If the heuristic is consistent and the goal is reached within
 * the expansions, the expanded states are, each once, those of
 * \f$ g^* + h < C^* \f$, then some of \f$ g^* + h = C^* \f$ and the goal;
 * with a heuristic that is only admissible, a state may be reopened, and
 * a state of \f$ g^* + h < C^* \f$ whose every path from the root has a
 * state of \f$ f \ge C^* \f$ may be missing. If the expansions end first,
 * the expanded states are those of least f (of largest g on ties) that A*
 * expands first. For each move ( s , t ) of an expanded s, the features
 * of s that t lacks are deleted and those of t that s lacks are added; a
 * deleted and an added feature of the same group make an edge of the DTG
 * of the group, of weight the number of the moves that make it, and the
 * set of the features changed is an operator, of weight the number of its
 * moves. The groups are those of the Domain if it is a FeatureGroupDomain,
 * and otherwise the connected components of the graph that joins every
 * deleted feature of a move to every added one; a feature that no move
 * changes has no group. */

template< FeatureDomain D >
class FeatureModel : public FeatureGraph {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using State = state_t< D >;                       ///< the state type
 using Cost = cost_t< D >;                         ///< the cost type

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// constructor, sampling the Domain with at most \p expansions expansions

 explicit FeatureModel( const D & domain , std::size_t expansions = 32768 )
  : FeatureGraph( domain.num_features() ) , f_domain( domain ) {
  sample( expansions );
  }

/*---------------------------- THE SAMPLE GRAPH ----------------------------*/
 /// the Domain

 [[nodiscard]] const D & domain( void ) const noexcept { return( f_domain ); }

 /// the states of the sample, the expanded ones first

 [[nodiscard]] const std::vector< State > & states( void ) const noexcept {
  return( v_state );
  }

/*------------------------------- ESTIMATES --------------------------------*/
 /// the overheads of the distribution x among p workers on the sample,
 /// with c the cost of sending a node relative to that of generating it
 /** \p x is any distribution with a method owner( s , p ). */

 template< class X >
 [[nodiscard]] DistributionEstimate estimate( const X & x , unsigned p ,
                                              double c = 1 ) const {
  std::vector< unsigned > own( v_state.size() );
  for( std::size_t k = 0 ; k < v_state.size() ; ++k )
   own[ k ] = p ? unsigned( x.owner( v_state[ k ] , p ) ) : 0;
  return( estimate_owners( own , p , c ) );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the features of s, increasing

 std::vector< std::uint32_t > features( const State & s ) const {
  std::vector< std::uint32_t > v;
  f_domain.for_each_feature( s , [ & ]( std::size_t i ) {
   v.push_back( std::uint32_t( i ) );
   } );
  std::sort( v.begin() , v.end() );
  return( v );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // A* up to the given expansions or to a goal, recording the sample and
 // the moves

 void sample( std::size_t expansions ) {
  struct Hash {
   const D * d;
   std::size_t operator()( const State & s ) const {
    return( std::size_t( d->hash( s ) ) );
    }
   };
  std::unordered_map< State , std::uint32_t , Hash > index(
                                                     16 , Hash{ &f_domain } );
  std::vector< Cost > g;
  std::vector< Cost > h;
  std::vector< bool > closed;
  // ( f , -g , index ) of the entries of OPEN, the smallest first
  using Entry = std::tuple< Cost , Cost , std::uint32_t >;
  std::priority_queue< Entry , std::vector< Entry > ,
                       std::greater< Entry > > open;
  const auto add = [ & ]( const State & s , Cost gs , Cost hs ) {
   const auto [ it , fresh ] = index.try_emplace( s ,
                                                  std::uint32_t( g.size() ) );
   const std::uint32_t k = it->second;
   if( fresh ) {
    g.push_back( gs );
    h.push_back( hs );
    closed.push_back( false );
    v_order.push_back( s );
    }
   else
    if( gs < g[ k ] ) {
     g[ k ] = gs;
     closed[ k ] = false;
     }
    else
     return( k );
   open.emplace( gs + hs , -gs , k );
   return( k );
   };

  const State s0 = f_domain.initial_state();
  add( s0 , Cost( 0 ) , Cost( f_domain.heuristic( s0 ) ) );
  std::vector< std::uint32_t > expanded;                 // in order
  std::vector< std::pair< std::uint32_t , std::uint32_t > > edge;
  std::map< std::vector< std::uint32_t > , double > ops;
  std::map< std::pair< std::uint32_t , std::uint32_t > , double > dtg ,
                                                                  sdtg;
  ADS::DisjointSets<> uf{ int( f_n ) };
  ADS::DisjointSets<> uf1{ int( FeatureGroupDomain< D > ? 1 : f_n ) };
  std::vector< bool > one( FeatureGroupDomain< D > ? 0 : f_n , false );
  std::vector< std::uint32_t > del , ins , chg;

  while( ! open.empty() && ( expanded.size() < expansions ) ) {
   const auto [ f , mg , k ] = open.top();
   open.pop();
   if( closed[ k ] || ( -mg != g[ k ] ) )
    continue;
   closed[ k ] = true;
   expanded.push_back( k );
   const State s = v_order[ k ];
   if( f_domain.is_goal( s ) )
    break;
   const auto fs = features( s );
   for( std::uint32_t i : fs ) {
    v_seen[ i ] = true;
    v_mass[ i ] += 1;
    }
   const Cost gs = g[ k ];
   std::vector< std::tuple< State , Cost , Cost > > succ;
   f_domain.for_each_successor( s , h[ k ] , [ & ]( const State & t , Cost c ,
                                                     Cost ht ) {
    succ.emplace_back( t , c , ht );
    } );
   for( const auto & [ t , c , ht ] : succ ) {
    const std::uint32_t kt = add( t , gs + c , ht );
    edge.emplace_back( k , kt );
    const auto ft = features( t );
    for( std::uint32_t i : ft )
     v_seen[ i ] = true;
    del.clear();
    ins.clear();
    std::set_difference( fs.begin() , fs.end() , ft.begin() , ft.end() ,
                         std::back_inserter( del ) );
    std::set_difference( ft.begin() , ft.end() , fs.begin() , fs.end() ,
                         std::back_inserter( ins ) );
    if( del.empty() && ins.empty() )
     continue;
    ++f_moves;
    if constexpr( ! FeatureGroupDomain< D > )
     if( ( del.size() == 1 ) && ( ins.size() == 1 ) ) {
      uf1.merge( int( del[ 0 ] ) , int( ins[ 0 ] ) );
      one[ del[ 0 ] ] = one[ ins[ 0 ] ] = true;
      }
    chg.clear();
    std::merge( del.begin() , del.end() , ins.begin() , ins.end() ,
                std::back_inserter( chg ) );
    const auto [ it , fresh ] = ops.try_emplace( chg , 0.0 );
    it->second += 1;
    for( std::uint32_t a : del )
     for( std::uint32_t b : ins ) {
      if constexpr( FeatureGroupDomain< D > ) {
       if( f_domain.feature_group( a ) != f_domain.feature_group( b ) )
        continue;
       }
      else
       uf.merge( int( a ) , int( b ) );
      dtg[ { std::min( a , b ) , std::max( a , b ) } ] += 1;
      if( fresh && ! FeatureTransitionDomain< D > )
       sdtg[ { std::min( a , b ) , std::max( a , b ) } ] += 1;
      }
    }
   }

  // the states, the expanded ones first, and the edges between them
  std::vector< std::uint32_t > pos( v_order.size() ,
                                    std::uint32_t( v_order.size() ) );
  for( std::uint32_t k : expanded ) {
   if( pos[ k ] != v_order.size() )     // reexpanded: one state only
    continue;
   pos[ k ] = std::uint32_t( v_state.size() );
   v_state.push_back( v_order[ k ] );
   }
  f_expanded = v_state.size();
  for( std::uint32_t k = 0 ; k < v_order.size() ; ++k )
   if( pos[ k ] == v_order.size() ) {
    pos[ k ] = std::uint32_t( v_state.size() );
    v_state.push_back( v_order[ k ] );
    }
  v_order.clear();
  v_order.shrink_to_fit();
  v_edge.reserve( edge.size() );
  for( const auto & [ s , t ] : edge )
   v_edge.emplace_back( pos[ s ] , pos[ t ] );

  // the ground transitions of the Domain
  if constexpr( FeatureTransitionDomain< D > )
   f_domain.for_each_feature_transition( [ & ]( std::size_t a ,
                                                std::size_t b ) {
    if constexpr( ! FeatureGroupDomain< D > )
     uf.merge( int( a ) , int( b ) );
    const auto x = std::uint32_t( std::min( a , b ) );
    const auto y = std::uint32_t( std::max( a , b ) );
    sdtg[ { x , y } ] += 1;
    } );

  // the groups of the features that the moves or the transitions change
  std::vector< bool > moved( f_n , false );
  for( const auto & [ fe , w ] : ops )
   for( std::uint32_t i : fe )
    moved[ i ] = true;
  for( const auto & [ e , w ] : sdtg )
   moved[ e.first ] = moved[ e.second ] = true;
  std::vector< std::uint32_t > id( f_n , no_group );
  std::uint32_t ng = 0;
  for( std::size_t i = 0 ; i < f_n ; ++i ) {
   if( ! moved[ i ] )
    continue;
   std::size_t r;
   if constexpr( FeatureGroupDomain< D > )
    r = f_domain.feature_group( i );
   else
    r = std::size_t( uf.find( int( i ) ) );
   if( r >= id.size() )
    id.resize( r + 1 , no_group );
   if( id[ r ] == no_group )
    id[ r ] = ng++;
   v_group[ i ] = id[ r ];
   }
  // the components: the groups, or else those of the moves that change
  // one feature, the other features by group
  if constexpr( FeatureGroupDomain< D > ) {
   v_comp = v_group;
   f_ncomp = ng;
   }
  else {
   std::unordered_map< std::size_t , std::uint32_t > cid;
   for( std::size_t i = 0 ; i < f_n ; ++i )
    if( v_group[ i ] != no_group ) {
     const std::size_t r = one[ i ] ? std::size_t( uf1.find( int( i ) ) )
                                    : f_n + v_group[ i ];
     v_comp[ i ] = cid.try_emplace( r , std::uint32_t( cid.size() ) )
                   .first->second;
     }
   f_ncomp = cid.size();
   }
  std::vector< bool > node( f_n , false );
  for( const auto & [ e , w ] : sdtg )
   node[ e.first ] = node[ e.second ] = true;
  v_members.assign( ng , {} );
  for( std::size_t i = 0 ; i < f_n ; ++i )
   if( ( v_group[ i ] != no_group ) && ( v_seen[ i ] || node[ i ] ) )
    v_members[ v_group[ i ] ].push_back( std::uint32_t( i ) );
  const auto arcs_of = []( const auto & m , auto & adj ) {
   for( const auto & [ e , w ] : m ) {
    adj[ e.first ].push_back( Arc{ e.second , w } );
    adj[ e.second ].push_back( Arc{ e.first , w } );
    }
   for( auto & a : adj )
    std::sort( a.begin() , a.end() , []( const Arc & x , const Arc & y ) {
     return( x.to < y.to );
     } );
   };
  arcs_of( dtg , v_adj );
  arcs_of( sdtg , v_sadj );

  // the operators by decreasing weight, and the fluency of the groups
  v_changes.assign( ng , 0 );
  std::vector< std::uint32_t > gs;
  for( auto & [ fe , w ] : ops ) {
   gs.clear();
   for( std::uint32_t i : fe )
    gs.push_back( v_group[ i ] );
   std::sort( gs.begin() , gs.end() );
   gs.erase( std::unique( gs.begin() , gs.end() ) , gs.end() );
   for( std::uint32_t x : gs )
    v_changes[ x ] += w;
   v_op.push_back( Operator{ fe , w } );
   }
  std::stable_sort( v_op.begin() , v_op.end() ,
                    []( const Operator & a , const Operator & b ) {
                     return( a.weight > b.weight );
                     } );

  // the features of the states, and their words in the groups
  const ADS::ZobristTable r( f_n ? f_n : 1 , 1 , 0x5eed );
  v_word.assign( v_state.size() * ng , 0 );
  v_soff.assign( 1 , 0 );
  for( std::size_t k = 0 ; k < v_state.size() ; ++k ) {
   f_domain.for_each_feature( v_state[ k ] , [ & ]( std::size_t i ) {
    v_sfeat.push_back( std::uint32_t( i ) );
    if( const auto x = v_group[ i ] ; x != no_group )
     v_word[ k * ng + x ] ^= r( i , 0 );
    } );
   v_soff.push_back( v_sfeat.size() );
   }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const D & f_domain;                                   ///< the Domain
 std::vector< State > v_order;           ///< the states, as discovered
 std::vector< State > v_state;           ///< the states of the sample
 };  // end( class( FeatureModel ) )

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/// the objective by which sparsest_cut_abstraction() cuts a DTG

//! [auto-distributions-sig-cut]
enum class CutObjective {
 sparsity ,          ///< the largest \f$ |S_1| |S_2| / w( S_1 , S_2 ) \f$,
                     ///< with the static weights
 sampled_sparsity ,  ///< the same, with the weights of the sample
 efficiency          ///< the largest \f$ 1 / ( ( 1 + c \, CO ) \, LB ) \f$,
                     ///< with the weights of the sample
 };
//! [auto-distributions-sig-cut]

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// the abstraction that gives the side side[ k ] of the node members[ k ]
 /// of each cut DTG, ignores the groups in ignored and keeps every other
 /// feature by itself: sides holds, by group, the sides of its members
 /// (empty for a group kept feature by feature)

 inline FeatureAbstraction cut_abstraction(
  const FeatureGraph & m ,
  const std::vector< std::vector< unsigned char > > & sides ,
  const std::vector< bool > & ignored ) {
  std::vector< std::uint32_t > a( m.num_features() , no_abstract_feature );
  std::uint32_t next = 0;
  std::vector< std::uint32_t > side_id;
  for( std::size_t g = 0 ; g < m.num_groups() ; ++g ) {
   if( ignored[ g ] || sides[ g ].empty() )
    continue;
   side_id.assign( 2 , no_abstract_feature );
   const auto & v = m.members( g );
   for( std::size_t k = 0 ; k < v.size() ; ++k ) {
    std::uint32_t & x = side_id[ sides[ g ][ k ] ? 1 : 0 ];
    if( x == no_abstract_feature )
     x = next++;
    a[ v[ k ] ] = x;
    }
   }
  for( std::size_t i = 0 ; i < m.num_features() ; ++i ) {
   const std::uint32_t g = m.group( i );
   if( ( g != FeatureGraph::no_group ) && ignored[ g ] )
    continue;
   if( a[ i ] == no_abstract_feature )
    a[ i ] = next++;
   }
  return( FeatureAbstraction::of( std::move( a ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the halves of Algorithm 4 of Jinnai and Fukunaga (JAIR 2017) on the
 /// DTG of the group g: side 0 grown from the node of least degree by the
 /// node with the most edges to it, until it holds half of the nodes

 inline std::vector< unsigned char > greedy_cut( const FeatureGraph & m ,
                                          std::size_t g ) {
  const auto & v = m.members( g );
  const std::size_t n = v.size();
  std::vector< unsigned char > side( n , 1 );
  if( n < 2 )
   return( side );
  std::unordered_map< std::uint32_t , std::size_t > at;
  for( std::size_t k = 0 ; k < n ; ++k )
   at[ v[ k ] ] = k;
  std::vector< std::size_t > deg( n , 0 ) , link( n , 0 );
  for( std::size_t k = 0 ; k < n ; ++k )
   for( const auto & e : m.static_arcs( v[ k ] ) )
    if( at.count( e.to ) )
     ++deg[ k ];
  const auto take = [ & ]( std::size_t k ) {
   side[ k ] = 0;
   for( const auto & e : m.static_arcs( v[ k ] ) )
    if( const auto it = at.find( e.to ) ; it != at.end() )
     ++link[ it->second ];
   };
  take( std::size_t( std::min_element( deg.begin() , deg.end() ) -
                     deg.begin() ) );
  for( std::size_t in = 1 ; 2 * in < n ; ++in ) {
   std::size_t best = n;
   for( std::size_t k = 0 ; k < n ; ++k )
    if( side[ k ] && ( ( best == n ) || ( link[ k ] > link[ best ] ) ) )
     best = k;
   take( best );
   }
  return( side );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the two sides of the DTG of the group g of best objective, with the
 /// static weights (a node weighing 1) for CutObjective::sparsity, and
 /// with those of the sample (a node weighing as the expanded states of its
 /// feature) otherwise: by enumeration up to 20 nodes, and by local search
 /// from several starts above

 inline std::vector< unsigned char > best_cut( const FeatureGraph & m ,
                                        std::size_t g , CutObjective o ,
                                        double c ) {
  const auto & v = m.members( g );
  const std::size_t n = v.size();
  if( n < 2 )
   return( std::vector< unsigned char >( n , 0 ) );
  std::unordered_map< std::uint32_t , std::size_t > at;
  for( std::size_t k = 0 ; k < n ; ++k )
   at[ v[ k ] ] = k;
  std::vector< std::vector< std::pair< std::size_t , double > > > adj( n );
  std::vector< double > q( n );
  double total = 0 , mass = 0;
  const bool unit = o == CutObjective::sparsity;
  for( std::size_t k = 0 ; k < n ; ++k ) {
   q[ k ] = unit ? 1 : m.mass( v[ k ] );
   mass += q[ k ];
   for( const auto & e : unit ? m.static_arcs( v[ k ] ) : m.arcs( v[ k ] ) )
    if( const auto it = at.find( e.to ) ; it != at.end() ) {
     adj[ k ].emplace_back( it->second , e.w );
     total += e.w / 2;
     }
   }
  if( mass <= 0 ) {
   std::fill( q.begin() , q.end() , 1 );
   mass = double( n );
   }

  // the value of a cut of weight w with mass m1 on side 1 (the larger the
  // better), a cut of weight 0 counting as one of an infinitesimal weight
  const double eps = total > 0 ? total * 1e-9 : 1;
  const auto value = [ & ]( double m1 , double w ) {
   const double a = std::max( mass - m1 , 0.0 ) , b = std::max( m1 , 0.0 );
   if( o != CutObjective::efficiency )
    return( a * b / std::max( w , eps ) );
   const double co = total > 0 ? w / total : 0;
   const double lb = std::max( a , b ) / ( mass / 2 );
   return( 1 / ( ( 1 + c * co ) * lb ) );
   };
  // the change of the cut weight if the node k changes side
  const auto delta = [ & ]( const std::vector< unsigned char > & s ,
                            std::size_t k ) {
   double d = 0;
   for( const auto & [ u , w ] : adj[ k ] )
    d += s[ u ] == s[ k ] ? w : -w;
   return( d );
   };

  std::vector< unsigned char > best( n , 0 );
  double best_v = value( 0 , 0 );
  if( n <= 20 ) {
   // the Gray code on the nodes 1 , ... , n - 1, node 0 on side 0
   std::vector< unsigned char > s( n , 0 );
   double m1 = 0 , w = 0;
   for( std::uint64_t i = 1 ; i < ( std::uint64_t( 1 ) << ( n - 1 ) ) ; ++i )
   {
    const std::size_t k = std::size_t( std::countr_zero( i ) ) + 1;
    w += delta( s , k );
    s[ k ] ^= 1;
    m1 += s[ k ] ? q[ k ] : -q[ k ];
    if( const double x = value( m1 , w ) ; x > best_v ) {
     best_v = x;
     best = s;
     }
    }
   return( best );
   }

  // passes of Fiduccia and Mattheyses from the greedy halves and from
  // the halves grown in breadth-first order from up to 16 nodes: in a
  // pass every node moves once, the one of best value first even if the
  // value drops, and the best of the cuts met is kept; the passes are
  // repeated while they improve
  std::vector< std::vector< unsigned char > > start;
  start.push_back( greedy_cut( m , g ) );
  const std::size_t seeds = std::min< std::size_t >( n , 16 );
  for( std::size_t j = 0 ; j < seeds ; ++j ) {
   const std::size_t r = j * n / seeds;
   std::vector< unsigned char > s( n , 1 );
   std::vector< std::size_t > fifo{ r };
   s[ r ] = 0;
   for( std::size_t h = 0 , in = 1 ; ( h < fifo.size() ) && ( 2 * in < n ) ;
        ++h )
    for( const auto & [ u , w ] : adj[ fifo[ h ] ] )
     if( s[ u ] && ( 2 * in < n ) ) {
      s[ u ] = 0;
      ++in;
      fifo.push_back( u );
      }
   start.push_back( std::move( s ) );
   }
  std::vector< unsigned char > locked( n );
  std::vector< std::size_t > moved;
  for( auto & s : start ) {
   double m1 = 0 , w = 0;
   for( std::size_t k = 0 ; k < n ; ++k ) {
    if( s[ k ] )
     m1 += q[ k ];
    for( const auto & [ u , x ] : adj[ k ] )
     if( ( u > k ) && ( s[ u ] != s[ k ] ) )
      w += x;
    }
   double cur = value( m1 , w );
   for( bool better = true ; better ; ) {
    better = false;
    std::fill( locked.begin() , locked.end() , 0 );
    moved.clear();
    double pm1 = m1 , pw = w , bx = cur;
    std::size_t bl = 0;                       // the moves of the best cut
    for( std::size_t step = 0 ; step < n ; ++step ) {
     std::size_t bk = n;
     double vx = 0;
     for( std::size_t k = 0 ; k < n ; ++k ) {
      if( locked[ k ] )
       continue;
      const double y = s[ k ] ? pm1 - q[ k ] : pm1 + q[ k ];
      const double x = value( y , pw + delta( s , k ) );
      if( ( bk == n ) || ( x > vx ) ) {
       bk = k;
       vx = x;
       }
      }
     pw += delta( s , bk );
     pm1 += s[ bk ] ? -q[ bk ] : q[ bk ];
     s[ bk ] ^= 1;
     locked[ bk ] = 1;
     moved.push_back( bk );
     if( vx > bx * ( 1 + 1e-12 ) ) {
      bx = vx;
      bl = moved.size();
      }
     }
    // back to the best cut of the pass
    for( std::size_t j = moved.size() ; j > bl ; --j )
     s[ moved[ j - 1 ] ] ^= 1;
    if( bl > 0 ) {
     better = true;
     cur = bx;
     m1 = 0;
     w = 0;
     for( std::size_t k = 0 ; k < n ; ++k ) {
      if( s[ k ] )
       m1 += q[ k ];
      for( const auto & [ u , x ] : adj[ k ] )
       if( ( u > k ) && ( s[ u ] != s[ k ] ) )
        w += x;
      }
     }
    }
   if( cur > best_v ) {
    best_v = cur;
    best = s;
    }
   }
  return( best );
  }

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/// GAZHDA*: each DTG cut in two halves by Algorithm 4 of Jinnai and
/// Fukunaga (JAIR 2017), the halves being the abstract features
/** Side 0 starts from the node of least degree and grows by the node with
 * the most edges to it until it holds \f$ \lceil n / 2 \rceil \f$ of the
 * \f$ n \f$ nodes, the ties going to the node of least index: the cut is
 * balanced (\f$ |S_2| \leq |S_1| \leq |S_2| + 1 \f$), whatever the edges
 * it cuts. The degrees are those of the DTG of the ground transitions
 * (FeatureModel::static_arcs()), as in the paper. */

[[nodiscard]] inline FeatureAbstraction greedy_abstraction(
 const FeatureGraph & m ) {
 std::vector< std::vector< unsigned char > > sides( m.num_groups() );
 for( std::size_t g = 0 ; g < m.num_groups() ; ++g )
  sides[ g ] = detail::greedy_cut( m , g );
 return( detail::cut_abstraction( m , sides ,
                                  std::vector< bool >( m.num_groups() ) ) );
 }

/*--------------------------------------------------------------------------*/
/// GRAZHDA*: each DTG cut in the two sides of best objective, which are
/// the abstract features [see Jinnai and Fukunaga, JAIR 2017, section 6]
/** With CutObjective::sparsity the cut maximizes the sparsity
 * \f$ |S_1| |S_2| / w( S_1 , S_2 ) \f$ of equation (6) of the paper, with
 * its weights: \f$ |S_i| \f$ the nodes of \f$ S_i \f$ and \f$ w \f$ the
 * ground operators that realize the edges cut, in either direction
 * (FeatureModel::static_arcs()). With CutObjective::sampled_sparsity the
 * weights are those of the sample: \f$ w \f$ the moves of the sample that
 * cross the cut and \f$ |S_i| \f$ the expanded states whose feature of the
 * group is in \f$ S_i \f$ (FeatureModel::mass()), so that a cut weighs the
 * part of the state space that the search visits rather than the domain
 * of the variable. With CutObjective::efficiency the cut maximizes the
 * estimated efficiency \f$ 1 / ( ( 1 + c \, CO ) \, LB ) \f$ of the DTG
 * alone, with CO the fraction of the weight of the sample that is cut and
 * LB the larger mass over half of the total; the paper finds the
 * objective min( CO + LB ) comparable to the sparsity and leaves the
 * others open. A cut of weight 0 counts as one of weight \f$ 10^{-9} \f$
 * of the total, so that among the cuts of weight 0 the most balanced wins.
 *
 * The DTGs of up to 20 nodes are cut optimally, by enumerating the
 * \f$ 2^{n-1} - 1 \f$ cuts with the first node on side 0 in the order of a
 * Gray code, in which one node changes side at each step and the weight of the
 * cut changes by the edges at that node only, so that the enumeration costs
 * \f$ O( 2^{n-1} ( \Delta + n ) ) \f$ for the largest degree \f$ \Delta \f$
 * (the paper uses a depth-first branch-and-bound on DTGs of fewer than 10
 * nodes). The larger DTGs are cut by the passes of Fiduccia and Mattheyses
 * (1982), which the paper suggests for them: in a pass each node changes side
 * once, the one that gives the best value first even if the value drops, so
 * that a pass can cross a valley that single improving moves cannot, and the
 * best cut met in the pass is kept; the passes start from the halves of
 * GAZHDA* and from halves grown in breadth-first order from up to 16 nodes,
 * and are repeated while they improve. The result is at least as good as each
 * start, with \f$ O( n^2 \bar{d} ) \f$ time per pass. */

[[nodiscard]] inline FeatureAbstraction sparsest_cut_abstraction(
 const FeatureGraph & m , CutObjective o = CutObjective::sparsity ,
 double c = 1 ) {
 std::vector< std::vector< unsigned char > > sides( m.num_groups() );
 for( std::size_t g = 0 ; g < m.num_groups() ; ++g )
  sides[ g ] = detail::best_cut( m , g , o , c );
 return( detail::cut_abstraction( m , sides ,
                                  std::vector< bool >( m.num_groups() ) ) );
 }

/*--------------------------------------------------------------------------*/
/// FAZHDA*: the fraction \p ignored of the groups of largest fluency
/// ignored, the others cut as by greedy_abstraction()
/** The fluency of a group is the fraction of the moves that change it [see
 * Jinnai and Fukunaga, JAIR 2017, section 4.2.2]: a group that nearly
 * every move changes would make nearly every move change the owner,
 * whatever the cut of the others. The paper counts the ground actions,
 * whereas FeatureModel::fluency() counts the moves of the sample, i.e.,
 * the ground actions weighed by how often the search applies them near
 * the root; the paper finds 0.3 the best fraction on the planning domains,
 * and \f$ \lfloor \mathrm{ignored} \cdot G \rfloor \f$ of the \f$ G \f$
 * groups are ignored, the ties going to the group of least index. */

[[nodiscard]] inline FeatureAbstraction fluency_abstraction(
 const FeatureGraph & m , double ignored = 0.3 ) {
 const std::size_t ng = m.num_groups();
 std::vector< std::size_t > by( ng );
 for( std::size_t g = 0 ; g < ng ; ++g )
  by[ g ] = g;
 std::stable_sort( by.begin() , by.end() ,
                   [ & ]( std::size_t a , std::size_t b ) {
                    return( m.fluency( a ) > m.fluency( b ) );
                    } );
 std::vector< bool > ign( ng , false );
 const auto k = std::size_t( std::max( 0.0 , ignored ) * double( ng ) );
 for( std::size_t j = 0 ; ( j < k ) && ( j < ng ) ; ++j )
  ign[ by[ j ] ] = true;
 std::vector< std::vector< unsigned char > > sides( ng );
 for( std::size_t g = 0 ; g < ng ; ++g )
  if( ! ign[ g ] )
   sides[ g ] = detail::greedy_cut( m , g );
 return( detail::cut_abstraction( m , sides , ign ) );
 }

namespace detail {

 /// the groups chosen greedily by the criterion of Zhou and Hansen (AAAI
 /// 2006) on the sample of m, until stop( features , abstract states ) of
 /// the groups chosen so far is true
 /** The abstract state of a state for a set P of groups is the set of its
  * features in the groups of P, coded by the exclusive or of random words
  * of those features; the abstract graph has the abstract states of the
  * states of the sample as nodes and an arc between the abstract states of
  * the two ends of each move of the sample that changes it. The criterion
  * is the largest out-degree of the abstract graph over its number of
  * nodes, which is evaluated for each group added to the current P, and
  * the group of least value is added (ties to the group of least fluency,
  * then of least index). stop is called before each addition with the
  * features of the groups that it would add and the abstract states that
  * the union would have. */

 template< class Stop >
 std::vector< bool > zhou_hansen_groups( const FeatureGraph & m ,
                                         Stop && stop ) {
  const std::size_t ng = m.num_groups();
  const auto & word = m.words();
  const std::size_t ns = ng ? word.size() / ng : 0;
  std::vector< std::uint64_t > key( ns , 0 ) , cand( ns );
  std::vector< bool > in( ng , false );
  std::size_t features = 0 , total = 0;
  for( std::size_t g = 0 ; g < ng ; ++g )
   total += m.members( g ).size();
  std::unordered_map< std::uint64_t , std::uint32_t > nodes;
  std::unordered_map< std::uint64_t , std::size_t > outdeg;
  struct PairHash {
   std::size_t operator()( const std::pair< std::uint64_t ,
                                            std::uint64_t > & x ) const {
    return( std::size_t( ADS::splitmix64( x.first ^
                                          ADS::splitmix64( x.second ) ) ) );
    }
   };
  std::unordered_set< std::pair< std::uint64_t , std::uint64_t > ,
                      PairHash > arcs;
  for( ;; ) {
   std::size_t best = ng , best_nodes = 0;
   double best_v = 0;
   for( std::size_t g = 0 ; g < ng ; ++g ) {
    if( in[ g ] || m.members( g ).empty() )
     continue;
    nodes.clear();
    outdeg.clear();
    arcs.clear();
    for( std::size_t k = 0 ; k < ns ; ++k ) {
     cand[ k ] = key[ k ] ^ word[ k * ng + g ];
     nodes.emplace( cand[ k ] , 0 );
     }
    std::size_t mx = 0;
    for( const auto & [ s , t ] : m.edges() )
     if( ( cand[ s ] != cand[ t ] ) &&
         arcs.emplace( cand[ s ] , cand[ t ] ).second )
      mx = std::max( mx , ++outdeg[ cand[ s ] ] );
    const double v = double( mx ) / double( nodes.size() );
    if( ( best == ng ) || ( v < best_v ) ||
        ( ( v == best_v ) && ( m.fluency( g ) < m.fluency( best ) ) ) ) {
     best = g;
     best_v = v;
     best_nodes = nodes.size();
     }
    }
   if( ( best == ng ) ||
       stop( features + m.members( best ).size() , best_nodes ) )
    break;
   in[ best ] = true;
   features += m.members( best ).size();
   for( std::size_t k = 0 ; k < ns ; ++k )
    key[ k ] ^= word[ k * ng + best ];
   if( features >= total )
    break;
   }
  return( in );
  }

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/// DAHDA*: Zobrist hashing of the abstract state made of the groups chosen
/// one at a time until they hold the fraction \p ratio of the features
/** The groups are chosen by the greedy abstraction of Zhou and Hansen (AAAI
 * 2006), which adds the group that minimizes the largest out-degree of the
 * abstract graph over its number of nodes, measured here on the abstract
 * graph of the sample [see detail::zhou_hansen_groups()]; Burns et al.
 * (JAIR 2010) stop before the abstract graph exceeds a given size [see
 * state_abstraction()], whereas DAHDA* adds groups as long as they hold
 * at most the fraction \p ratio of the features (at least one group),
 * which keeps the load balanced on instances of any size [see Jinnai and
 * Fukunaga, JAIR 2017, appendix A, where 0.3 is the best fraction]. The
 * features of the other groups are ignored. */

[[nodiscard]] inline FeatureAbstraction dynamic_state_abstraction(
 const FeatureGraph & m , double ratio = 0.3 ) {
 std::size_t total = 0;
 for( std::size_t g = 0 ; g < m.num_groups() ; ++g )
  total += m.members( g ).size();
 const double limit = ratio * double( total );
 std::size_t taken = 0;
 const auto in = detail::zhou_hansen_groups( m , [ & ]( std::size_t f ,
                                                        std::size_t ) {
  const bool over = ( taken > 0 ) && ( double( f ) > limit );
  taken = f;
  return( over );
  } );
 std::vector< bool > ign( m.num_groups() );
 for( std::size_t g = 0 ; g < ign.size() ; ++g )
  ign[ g ] = ! in[ g ];
 return( detail::cut_abstraction(
          m , std::vector< std::vector< unsigned char > >( ign.size() ) ,
          ign ) );
 }

/*--------------------------------------------------------------------------*/
/// AHDA*: as dynamic_state_abstraction(), but the groups are added as long
/// as the abstract graph of the sample has at most \p max_states nodes
/** It is the abstraction of Burns et al. (JAIR 2010) for planning, i.e.,
 * that of Zhou and Hansen (AAAI 2006) with the bound \f$ N_{\max} \f$ on
 * the abstract graph, here measured on the sample: the group whose
 * addition would exceed it is not added. */

[[nodiscard]] inline FeatureAbstraction state_abstraction(
 const FeatureGraph & m , std::size_t max_states = 1000 ) {
 const auto in = detail::zhou_hansen_groups( m , [ & ]( std::size_t ,
                                                        std::size_t n ) {
  return( n > max_states );
  } );
 std::vector< bool > ign( m.num_groups() );
 for( std::size_t g = 0 ; g < ign.size() ; ++g )
  ign[ g ] = ! in[ g ];
 return( detail::cut_abstraction(
          m , std::vector< std::vector< unsigned char > >( ign.size() ) ,
          ign ) );
 }

/*--------------------------------------------------------------------------*/
/// OZHDA*: a Zobrist table in which the most frequent operators change no
/// bit of the key
/** The table is drawn from the seed; then, for the operators by decreasing
 * weight, up to the fraction \p fraction of them, the first feature x of the
 * operator that no previous operator has fixed gets as the high 32 bits of
 * \f$ R[ x ] \f$ the exclusive or of those of the other features of the
 * operator, and all of them are fixed [see Jinnai and Fukunaga, JAIR 2017,
 * section 2.4, and ICAPS 2016, section 4]. Since an entry changes only while
 * none of the operators already processed holds its feature, the high bits of
 * \f$ \bigoplus_{x \in a} R[ x ] \f$ stay 0 for every operator a that fixed a
 * feature, and a move of a keeps the key, and then the owner, of its parent.
 * The paper processes all the actions, by increasing number of preconditions,
 * and sets the whole entry; here the order is by frequency in the sample, the
 * fraction (1 for all of them) is a parameter, and only the 32 bits of the key
 * are set, so that the low bits stay random and the hash still tells the
 * states apart. With \p as_paper, the whole entry is set and the operators go
 * by increasing number of features changed, which stands for the preconditions
 * of the paper (a FeatureDomain gives no preconditions); ties keep the order
 * by frequency. Since each operator joins its unfixed feature to the others,
 * the operators of a DTG join whole paths of it, and a large fraction balances
 * the load badly. */

[[nodiscard]] inline std::vector< std::uint64_t > operator_table(
 const FeatureGraph & m , double fraction = 0.2 ,
 std::uint64_t seed = 1 , bool as_paper = false ) {
 auto r = FeatureAbstraction::identity( m.num_features() ).table( seed );
 std::vector< bool > fixed( m.num_features() , false );
 std::vector< const FeatureGraph::Operator * > ops;
 for( const auto & a : m.operators() )
  ops.push_back( &a );
 if( as_paper )
  std::stable_sort( ops.begin() , ops.end() ,
                    []( const auto * a , const auto * b ) {
                     return( a->features.size() < b->features.size() );
                     } );
 const auto k = std::size_t( std::ceil( std::clamp( fraction , 0.0 , 1.0 ) *
                                        double( ops.size() ) ) );
 const std::uint64_t low = as_paper ? 0 : 0xFFFFFFFF;
 for( std::size_t j = 0 ; j < k ; ++j ) {
  const auto & fe = ops[ j ]->features;
  if( fe.size() < 2 )
   continue;
  const auto x = std::find_if( fe.begin() , fe.end() ,
                               [ & ]( std::uint32_t i ) {
                                return( ! fixed[ i ] );
                                } );
  if( x == fe.end() )
   continue;
  std::uint64_t hi = 0;
  for( std::uint32_t i : fe )
   if( i != *x )
    hi ^= r[ i ] & ~low;
  r[ *x ] = hi | ( r[ *x ] & low );
  for( std::uint32_t i : fe )
   fixed[ i ] = true;
  }
 return( r );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS Gf2Basis ------------------------------*/
/*--------------------------------------------------------------------------*/
/// a basis of a subspace V of \f$ GF(2)^n \f$, kept in echelon form
/** insert() reduces a vector by the rows, each of which has a pivot that
 * no previous row has, and appends what is left if it is not 0;
 * reduced() returns the rows in reduced row echelon form, where no row has
 * a bit at the pivot of another row. */

class Gf2Basis {

 public:

 /// a vector of \f$ GF(2)^n \f$, by words of 64 bits
 using Vector = std::vector< std::uint64_t >;

 /// the basis of \f$ \{ 0 \} \f$ in \f$ GF(2)^n \f$

 explicit Gf2Basis( std::size_t n ) : f_w( ( n + 63 ) / 64 ) {}

 /// the dimension of V

 [[nodiscard]] std::size_t rank( void ) const noexcept {
  return( v_row.size() );
  }

 /// adds to V the vector of the set bits \p bits; true if V grows

 bool insert( const std::vector< std::uint32_t > & bits ) {
  Vector v( f_w , 0 );
  for( std::uint32_t i : bits )
   v[ i / 64 ] ^= std::uint64_t( 1 ) << ( i % 64 );
  for( std::size_t r = 0 ; r < v_row.size() ; ++r )
   if( ( v[ v_piv[ r ] / 64 ] >> ( v_piv[ r ] % 64 ) ) & 1 )
    for( std::size_t k = 0 ; k < f_w ; ++k )
     v[ k ] ^= v_row[ r ][ k ];
  for( std::size_t k = 0 ; k < f_w ; ++k )
   if( v[ k ] ) {
    v_piv.push_back( std::uint32_t( k * 64 + std::countr_zero( v[ k ] ) ) );
    v_row.push_back( std::move( v ) );
    return( true );
    }
  return( false );
  }

 /// the rows in reduced row echelon form, and their pivots

 [[nodiscard]] std::pair< std::vector< Vector > ,
                         std::vector< std::uint32_t > > reduced( void ) const
 {
  auto row = v_row;
  // row r lacks the pivots of the rows before it; clearing from the last
  // row backwards the pivots of the later rows leaves those absent too
  for( std::size_t r = row.size() ; r-- > 0 ; )
   for( std::size_t q = r + 1 ; q < row.size() ; ++q )
    if( ( row[ r ][ v_piv[ q ] / 64 ] >> ( v_piv[ q ] % 64 ) ) & 1 )
     for( std::size_t k = 0 ; k < f_w ; ++k )
      row[ r ][ k ] ^= row[ q ][ k ];
  return( std::pair( std::move( row ) , v_piv ) );
  }

 private:

 std::size_t f_w;                          ///< the words of a vector
 std::vector< Vector > v_row;              ///< the rows
 std::vector< std::uint32_t > v_piv;       ///< the pivot of each row

 };  // end( class( Gf2Basis ) )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// a Zobrist table whose key vanishes on the subspace V of the change
/// vectors in basis
/** Each feature that is not a pivot of the reduced basis gets a random
 * entry; a pivot x of the row \f$ v \f$ gets as the bits of \p mask of
 * \f$ R[ x ] \f$ (by default the high 32, the key) the exclusive or of
 * those of the other features of \f$ v \f$, which are not pivots, and
 * random other bits. Then \f$ \bigoplus_{y \in v} R[ y ] \f$ has the bits
 * of mask 0 for every row, hence for every vector of V, and the rows of the
 * bits of mask are uniform in the annihilator of V. */

[[nodiscard]] inline std::vector< std::uint64_t > kernel_table(
 std::size_t n , const Gf2Basis & basis , std::uint64_t seed = 1 ,
 std::uint64_t mask = 0xFFFFFFFF00000000 ) {
 auto r = FeatureAbstraction::identity( n ).table( seed );
 const auto [ row , piv ] = basis.reduced();
 for( std::size_t q = 0 ; q < row.size() ; ++q ) {
  std::uint64_t hi = 0;
  for( std::size_t k = 0 ; k < row[ q ].size() ; ++k )
   for( std::uint64_t w = row[ q ][ k ] ; w ; w &= w - 1 ) {
    const std::size_t x = k * 64 + std::size_t( std::countr_zero( w ) );
    if( x != piv[ q ] )
     hi ^= r[ x ] & mask;
    }
  r[ piv[ q ] ] = hi | ( r[ piv[ q ] ] & ~mask );
  }
 return( r );
 }

/*--------------------------------------------------------------------------*/

 namespace detail {

/*--------------------------------------------------------------------------*/
 // inserts into b the vectors that span the subspace V_A of the projection
 // a: e_x for each ignored x, e_y + e_x for consecutive members y < x of an
 // abstract feature

 inline void insert_abstraction( const FeatureAbstraction & a , Gf2Basis & b )
 {
  std::vector< std::uint32_t > last( a.num_abstract , no_abstract_feature );
  for( std::uint32_t x = 0 ; x < a.abstract.size() ; ++x ) {
   const std::uint32_t v = a.abstract[ x ];
   if( v == no_abstract_feature )
    b.insert( { x } );
   else {
    if( last[ v ] != no_abstract_feature )
     b.insert( { last[ v ] , x } );
    last[ v ] = x;
    }
   }
  }

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/// KZHDA*: the Zobrist table whose key vanishes on the change vectors of
/// operators of the sample chosen to give the largest estimated efficiency
/// among p workers
/** A state is the vector \f$ x( s ) \in GF(2)^n \f$ of its features, and
 * the key of Zobrist hashing is \f$ H x( s ) \f$, with \f$ H \f$ the
 * \f$ 32 \times n \f$ matrix of the high bits of the table: a move from s
 * to t with change vector \f$ \delta = x( s ) \oplus x( t ) \f$ keeps the
 * key, and then the owner, if and only if \f$ H \delta = 0 \f$ (with
 * \f$ p = 2^b \f$ workers the owner is the first b bits of the key, and it
 * is kept if and only if the first b rows vanish on \f$ \delta \f$). The
 * subspace \f$ V \f$ on which \f$ H \f$ vanishes [see kernel_table()] is
 * grown greedily over the \p candidates operators of largest weight, by
 * decreasing weight: an operator already in \f$ V \f$ costs nothing, and
 * another one is kept if the table of the larger \f$ V \f$ has a larger
 * value than the current one, and dropped otherwise. The value is the
 * smaller of the efficiencies estimated on the sample among p and among
 * 2 p workers [see FeatureGraph::estimate_table()]: the sample holds the
 * states nearest to the root, and a subspace that balances them among p
 * workers only by a few owner classes balances the later states badly,
 * which the estimate among 2 p workers exposes. The table of every
 * \f$ V \f$ is drawn from the same seed, a feature that is not a pivot
 * keeping its entry, so that two steps differ only in the entries that
 * the new operator forces. The start is \f$ V = \{ 0 \} \f$, Zobrist
 * hashing, or, if \p start is not nullptr, the subspace of the feature
 * projection *start, i.e., the span of the \f$ e_x \oplus e_y \f$ with
 * x and y of the same abstract feature and of the \f$ e_x \f$ with x
 * ignored, whose tables are those of Abstract Zobrist hashing with that
 * projection; the result is never estimated worse than the start by the
 * smaller of its efficiencies among p and 2 p workers, the criterion of the
 * growth (the efficiency among p workers alone may fall). Each
 * step costs the reduction of the basis and one estimate, i.e., about the
 * features of the states of the sample. */

[[nodiscard]] inline std::vector< std::uint64_t > kernel_selection_table(
 const FeatureGraph & m , unsigned p , double c = 1 ,
 std::uint64_t seed = 1 , std::size_t candidates = 1024 ,
 const FeatureAbstraction * start = nullptr ) {
 const auto & ops = m.operators();
 Gf2Basis basis( m.num_features() );
 if( start )
  detail::insert_abstraction( *start , basis );
 auto best = kernel_table( m.num_features() , basis , seed );
 // the efficiency estimated among p and among 2 p workers, the smaller
 const auto value = [ & ]( const std::vector< std::uint64_t > & t ) {
  return( std::min( m.estimate_table( t , p , c ).efficiency ,
                    m.estimate_table( t , 2 * p , c ).efficiency ) );
  };
 double best_e = value( best );
 for( std::size_t j = 0 ; j < std::min( candidates , ops.size() ) ; ++j ) {
  Gf2Basis next = basis;
  if( ! next.insert( ops[ j ].features ) )
   continue;                                   // already in V
  auto t = kernel_table( m.num_features() , next , seed );
  if( const double e = value( t ) ;
      e > best_e ) {
   best_e = e;
   best = std::move( t );
   basis = std::move( next );
   }
  }
 return( best );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS LinearEstimate ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the overheads among p workers of the tables drawn uniformly among those
/// that vanish on a subspace V, in expectation over the draw
/** With \f$ E \f$ the expanded states of the sample, \f$ C_1 , \ldots ,
 * C_m \f$ the classes of the relation \f$ x( s ) + x( t ) \in V \f$ on
 * \f$ E \f$ and \f$ \sigma^2 = \frac{1}{p} \sum_i ( p | S_i | / | E | - 1
 * )^2 \f$ the variance of the scaled loads of a table:
 *
 * - omega, the fraction \f$ \omega \f$ of the edges of the sample whose
 *   change vector is outside \f$ V \f$;
 *
 * - kappa, \f$ \kappa = \sum_j ( | C_j | / | E | )^2 \f$, the probability
 *   that two states drawn from \f$ E \f$ are in one class;
 *
 * - co, \f$ ( 1 - 1 / p ) \omega \f$, the expected estimated CO, exact for
 *   p a power of 2 and within \f$ 2^{-32} \omega \f$ otherwise;
 *
 * - sigma2, \f$ ( p - 1 ) \kappa \f$, the expectation of \f$ \sigma^2 \f$
 *   for p a power of 2;
 *
 * - lb_low, \f$ p \max_j | C_j | / | E | \f$ (at least 1), a lower bound on
 *   the estimated lb of every table that vanishes on \f$ V \f$;
 *
 * - lb_high, \f$ 1 + \sqrt{ p ( p - 1 ) \kappa } \f$, an upper bound on the
 *   expected estimated lb for p a power of 2. */

struct LinearEstimate {

 double omega = 0;           ///< the edges outside V
 double kappa = 0;           ///< the collision probability of the classes
 double co = 0;              ///< the expected communication overhead
 double sigma2 = 0;          ///< the expected variance of the loads
 double lb_low = 1;          ///< the lower bound on the load balance
 double lb_high = 1;         ///< the bound on its expectation

 };  // end( struct( LinearEstimate ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS CodedKernel ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the result of coded_kernel(): the table and what is known of it

struct CodedKernel {

 std::vector< std::uint64_t > table;   ///< the table, one entry per feature
 Gf2Basis basis{ 0 };                  ///< a basis of V
 std::size_t rank = 0;                 ///< the dimension of V
 LinearEstimate estimate;              ///< that of V among p workers
 double psi_mean = 0;      ///< the mean of the linearized cost over the
                           ///< tables that vanish on V
 double psi = 0;           ///< the linearized cost of the table
 unsigned rows = 0;        ///< the rows of the key chosen, log2 p or 0
 bool capped = false;      ///< true if a row could not be chosen within
                           ///< the conditional expectation
 std::size_t paths = 0;    ///< the open paths [see CodedKernelOptions]
 std::size_t block = 1;    ///< the side of their boxes, 1 if none
 double start_value = 0;   ///< the value of phase 1 at its start
 double value = 0;         ///< the value of phase 1 at its end

 };  // end( struct( CodedKernel ) )

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS CodedKernelOptions ------------------------*/
/*--------------------------------------------------------------------------*/
/// the variants of phase 1 of coded_kernel(), all off by default
/** - groups: besides the change vectors of the edges, phase 1 proposes
 *   their projections on the components of the features [see
 *   FeatureGraph::component()], each weighing the edges whose change vector
 *   contains it, so that the moves that are sums of independent changes
 *   (an alignment advancing several sequences) offer the single changes,
 *   of which the subspace of Abstract Zobrist hashing is the span;
 *
 * - ordinal: the components whose DTG is a path of consecutive features,
 *   with the feature of the root at one end (a position along a
 *   sequence, a column of a grid), are extended beyond the sample to the
 *   consecutive features that no state of the sample has, and cut in boxes
 *   of w consecutive features from the root, whose differences are added to
 *   the start; w is the side of least value with the collision probability
 *   of the frontier of the sample [see frontier], among 1, 2, 3, 4, 6, 8,
 *   12, ... up to the longest path;
 *
 * - frontier: the collision probability of the value is that of the states
 *   generated and not expanded by the sample rather than that of the
 *   expanded ones, i.e., of the states that the search expands next;
 *
 * - beyond: phase 1 goes on for at most this many steps past the last
 *   improvement, each step adding the candidate of least value even if the
 *   value grows, and returns the best subspace met along the way;
 *
 * - local: at most this many evaluations of a local search from the
 *   subspace of phase 1, which removes one of the vectors that phase 1 has
 *   added, and possibly adds the best candidate in its place, as long as
 *   the value decreases. */

//! [auto-distributions-sig-ckopt]
struct CodedKernelOptions {

 bool groups = false;        ///< the projections on the components too
 bool ordinal = false;       ///< the boxes of the open paths
 bool frontier = false;      ///< the collisions of the frontier
 std::size_t beyond = 0;     ///< the steps past a local minimum
 std::size_t local = 0;      ///< the evaluations of the local search

 };  // end( struct( CodedKernelOptions ) )
//! [auto-distributions-sig-ckopt]

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

 namespace detail {

/*--------------------------------------------------------------------------*/
 // the classes of a subspace V on the states of a sample: the key of each
 // state by 64 rows drawn uniformly in the annihilator of V (two states of
 // distinct classes get the same key with probability 2^-64), the expanded
 // states of each key, the sum of their squares, the largest and the edges
 // whose ends have different keys

 struct Gf2Classes {
  std::vector< std::uint64_t > key;
  std::unordered_map< std::uint64_t , std::uint64_t > count;
  std::uint64_t collisions = 0;
  std::uint64_t largest = 0;
  std::uint64_t outside = 0;
  std::vector< std::uint64_t > table;     // the 64 rows, by feature
  std::unordered_map< std::uint64_t , std::uint64_t > fcount;  // frontier
  std::uint64_t fcollisions = 0;
  };

 inline Gf2Classes gf2_classes( const FeatureGraph & m , const Gf2Basis & b ,
                                std::uint64_t seed ) {
  auto t = kernel_table( m.num_features() , b , seed , ~std::uint64_t( 0 ) );
  Gf2Classes c;
  const std::size_t ns = m.num_states();
  c.key.resize( ns );
  for( std::size_t k = 0 ; k < ns ; ++k ) {
   std::uint64_t z = 0;
   for( auto [ i , e ] = m.state_features( k ) ; i != e ; ++i )
    z ^= t[ *i ];
   c.key[ k ] = z;
   }
  for( std::size_t k = 0 ; k < m.num_expanded() ; ++k )
   ++c.count[ c.key[ k ] ];
  for( const auto & [ k , a ] : c.count ) {
   c.collisions += a * a;
   c.largest = std::max( c.largest , a );
   }
  for( const auto & [ s , u ] : m.edges() )
   c.outside += c.key[ s ] != c.key[ u ];
  for( std::size_t k = m.num_expanded() ; k < ns ; ++k )
   ++c.fcount[ c.key[ k ] ];
  for( const auto & [ k , a ] : c.fcount )
   c.fcollisions += a * a;
  c.table = std::move( t );
  return( c );
  }

/*--------------------------------------------------------------------------*/
 // a component whose DTG is a path of the consecutive features lo to hi,
 // the feature of the root being root, lo or hi
 struct OpenPath {
  std::uint32_t lo , hi , root;
  };

 // the components whose DTG (the static edges between their features) is
 // a path of consecutive features with the feature of the root at one
 // end, extended away from the root to the consecutive features of no
 // group that no state of the sample has; a feature that two paths reach
 // goes to the nearer end, and the paths that no feature extends are left
 // out
 inline std::vector< OpenPath > open_paths( const FeatureGraph & m ) {
  const std::size_t n = m.num_features() , nc = m.num_components();
  std::vector< std::vector< std::uint32_t > > mem( nc );
  for( std::size_t i = 0 ; i < n ; ++i )
   if( m.component( i ) != FeatureGraph::no_group )
    mem[ m.component( i ) ].push_back( std::uint32_t( i ) );
  std::vector< std::uint32_t > rf( nc , FeatureGraph::no_group );
  if( m.num_states() > 0 )
   for( auto [ i , e ] = m.state_features( 0 ) ; i != e ; ++i )
    if( const auto c = m.component( *i ) ; c != FeatureGraph::no_group )
     rf[ c ] = *i;
  std::vector< OpenPath > path;
  for( std::size_t c = 0 ; c < nc ; ++c ) {
   const auto & v = mem[ c ];
   if( ( v.size() < 2 ) || ( v.back() - v.front() + 1 != v.size() ) ||
       ( ( rf[ c ] != v.front() ) && ( rf[ c ] != v.back() ) ) )
    continue;
   bool ok = true;
   for( std::uint32_t x : v ) {
    bool next = x == v.back();
    for( const auto & a : m.static_arcs( x ) )
     if( m.component( a.to ) == c ) {
      if( ( a.to + 1 != x ) && ( a.to != x + 1 ) )
       ok = false;
      next = next || ( a.to == x + 1 );
      }
    ok = ok && next;
    }
   if( ok )
    path.push_back( OpenPath{ v.front() , v.back() , rf[ c ] } );
   }
  // the features beyond each path, the nearer end on a tie of two paths
  constexpr std::uint32_t none = 0xFFFFFFFF;
  std::vector< std::uint32_t > by( n , none ) , dist( n , none );
  const auto free = [ & ]( std::size_t x ) {
   return( ( m.group( x ) == FeatureGraph::no_group ) && ! m.seen( x ) );
   };
  const auto claim = [ & ]( std::size_t x , std::uint32_t d ,
                            std::uint32_t k ) {
   if( d < dist[ x ] ) {
    dist[ x ] = d;
    by[ x ] = k;
    }
   };
  for( std::uint32_t k = 0 ; k < path.size() ; ++k ) {
   const auto & q = path[ k ];
   if( q.root == q.lo )
    for( std::size_t x = std::size_t( q.hi ) + 1 ; ( x < n ) && free( x ) ;
         ++x )
     claim( x , std::uint32_t( x - q.hi ) , k );
   else
    for( std::size_t x = q.lo ; ( x-- > 0 ) && free( x ) ; )
     claim( x , std::uint32_t( q.lo - x ) , k );
   }
  std::vector< OpenPath > out;
  for( std::uint32_t k = 0 ; k < path.size() ; ++k ) {
   auto q = path[ k ];
   if( q.root == q.lo )
    while( ( std::size_t( q.hi ) + 1 < n ) && ( by[ q.hi + 1 ] == k ) )
     ++q.hi;
   else
    while( ( q.lo > 0 ) && ( by[ q.lo - 1 ] == k ) )
     --q.lo;
   if( ( q.hi != path[ k ].hi ) || ( q.lo != path[ k ].lo ) )
    out.push_back( q );
   }
  return( out );
  }

/*--------------------------------------------------------------------------*/
 // inserts into b the differences of the consecutive features of the open
 // paths in one box of side w, the boxes counted from the root
 inline void insert_boxes( const std::vector< OpenPath > & path ,
                           std::size_t w , Gf2Basis & b ) {
  if( w < 2 )
   return;
  for( const auto & q : path )
   for( std::uint32_t x = q.lo ; x < q.hi ; ++x ) {
    const std::size_t d = q.root == q.lo ? x - q.lo : q.hi - x - 1;
    if( d % w != w - 1 )
     b.insert( { x , x + 1 } );
    }
  }

/*--------------------------------------------------------------------------*/
 // the LinearEstimate among p workers of the classes c

 inline LinearEstimate linear_estimate( const FeatureGraph & m ,
                                        const Gf2Classes & c , unsigned p ) {
  LinearEstimate e;
  const double ne = double( m.num_expanded() ) , pp = p ? p : 1;
  if( ne == 0 )
   return( e );
  e.omega = m.edges().empty() ? 0
            : double( c.outside ) / double( m.edges().size() );
  e.kappa = double( c.collisions ) / ( ne * ne );
  e.co = ( 1 - 1 / pp ) * e.omega;
  e.sigma2 = ( pp - 1 ) * e.kappa;
  e.lb_low = std::max( 1.0 , pp * double( c.largest ) / ne );
  e.lb_high = 1 + std::sqrt( pp * e.sigma2 );
  return( e );
  }

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/// the LinearEstimate among p workers of the tables that vanish on the span
/// of basis, from the classes of the expanded states of the sample
/** The classes are told apart by 64 random rows in the annihilator of
 * \f$ V \f$ drawn from the seed, so that two states of distinct classes are
 * taken as one class with probability \f$ 2^{-64} \f$. */

[[nodiscard]] inline LinearEstimate linear_estimate( const FeatureGraph & m ,
 const Gf2Basis & basis , unsigned p , std::uint64_t seed = 1 ) {
 return( detail::linear_estimate( m , detail::gf2_classes( m , basis ,
                                                           seed ) , p ) );
 }

/*--------------------------------------------------------------------------*/
/// CZHDA*: the subspace on which the key vanishes chosen by the exact
/// expectations of its overheads, and the rows of the owner by conditional
/// expectations
/** In the notation of LinearEstimate, the value of a subspace \f$ V \f$ is
 * \f$ J( V ) = ( 1 + c \, ( 1 - 1 / p ) \omega ) ( 1 + z \sqrt{ ( p - 1 )
 * \kappa } ) \f$, the estimated efficiency with the expected CO and the load
 * balance of a maximum of p loads of variance \f$ \sigma^2 \f$; \f$ z \f$ is
 * \f$ \sqrt{ 2 \ln p } \f$ if \p z is not positive (that of a maximum of p
 * Gaussian deviates), and \f$ z = \sqrt{ p } \f$ gives the bound lb_high.
 * Phase 1 starts from \f$ V = \{ 0 \} \f$, or from the subspace of the
 * projection *start, and groups the edges of the sample outside \f$ V \f$
 * by their change vector modulo \f$ V \f$; of the \p candidates heaviest
 * groups it adds to \f$ V \f$ the one of least \f$ J \f$, computed without
 * drawing a table (the classes of a group \f$ \delta \f$ merge in pairs
 * \f$ C \f$, \f$ C + \delta \f$), as long as \f$ J \f$ decreases. Phase 2,
 * for p a power of 2 up to \f$ 2^{16} \f$, chooses the first
 * \f$ b = \log_2 p \f$ rows of the key, which are the owner, in the
 * annihilator of \f$ V \f$, one at a time among rows drawn from the seed,
 * each minimizing the conditional expectation, the later rows being uniform,
 * of the linearization \f$ \Psi = \alpha \, \mathrm{co} + \beta \sigma^2
 * \f$ of \f$ J \f$ at the expectations of phase 1; a row is taken as soon
 * as one is not above the current conditional expectation, after at most 16
 * draws of 64 rows, so that, unless capped, \f$ \Psi \f$ of the table is at
 * most its mean over the tables that vanish on \f$ V \f$. The other rows
 * of the key are uniform in the annihilator of \f$ V \f$ and the low 32 bits
 * random, as in kernel_table(). The options \p o change phase 1 only [see
 * CodedKernelOptions]: with the default ones it is the phase described
 * above. */

[[nodiscard]] inline CodedKernel coded_kernel( const FeatureGraph & m ,
 unsigned p , double c = 1 , std::uint64_t seed = 1 ,
 const FeatureAbstraction * start = nullptr , double z = 0 ,
 std::size_t candidates = 16 , const CodedKernelOptions & o = {} ) {
 const std::size_t n = m.num_features();
 const auto & edges = m.edges();
 const double pp = p ? p : 1 , ne = double( m.num_expanded() ) ,
              nedge = double( edges.size() ) ,
              nfr = double( m.num_states() - m.num_expanded() );
 if( z <= 0 )
  z = pp > 1 ? std::sqrt( 2 * std::log( pp ) ) : 0;
 Gf2Basis basis( n );
 if( start )
  detail::insert_abstraction( *start , basis );
 const std::uint64_t cseed = ADS::splitmix64( seed ^ 0x6A09E667F3BCC909 );
 const auto value = [ & ]( double omega , double coll ) {
  return( ( 1 + c * ( 1 - 1 / pp ) * omega ) *
          ( 1 + z * std::sqrt( ( pp - 1 ) * coll / ( ne * ne ) ) ) );
  };
 // the value with the collisions of the frontier, if any
 const auto fvalue = [ & ]( double omega , double coll ) {
  return( ( 1 + c * ( 1 - 1 / pp ) * omega ) *
          ( 1 + z * std::sqrt( ( pp - 1 ) * coll / ( nfr * nfr ) ) ) );
  };
 const bool front = o.frontier && ( nfr > 0 );
 const auto value_of = [ & ]( const detail::Gf2Classes & q ) {
  const double om = nedge > 0 ? double( q.outside ) / nedge : 0;
  return( front ? fvalue( om , double( q.fcollisions ) )
                : value( om , double( q.collisions ) ) );
  };
 const bool run = ( pp > 1 ) && ( ne > 0 ) && ( nedge > 0 );
 CodedKernel out;

 // the boxes of the open paths, of the side of least value on the frontier
 if( o.ordinal && run ) {
  const auto path = detail::open_paths( m );
  out.paths = path.size();
  std::size_t longest = 0;
  for( const auto & q : path )
   longest = std::max< std::size_t >( longest , q.hi - q.lo + 1 );
  if( longest > 1 ) {
   const auto fv = [ & ]( const detail::Gf2Classes & q ) {
    const double om = double( q.outside ) / nedge;
    return( nfr > 0 ? fvalue( om , double( q.fcollisions ) )
                    : value( om , double( q.collisions ) ) );
    };
   double best_v = fv( detail::gf2_classes( m , basis , cseed ) );
   Gf2Basis best_b = basis;
   for( std::size_t w = 2 ; w <= longest ;
        w = std::has_single_bit( w ) ? 3 * w / 2 : 4 * w / 3 ) {
    Gf2Basis bw = basis;
    detail::insert_boxes( path , w , bw );
    if( const double v = fv( detail::gf2_classes( m , bw , cseed ) ) ;
        v < best_v ) {
     best_v = v;
     best_b = std::move( bw );
     out.block = w;
     }
    }
   basis = std::move( best_b );
   }
  }
 const Gf2Basis base = basis;
 auto cl = detail::gf2_classes( m , basis , cseed );

 // the change vectors of the edges, by component, if their projections
 // are proposed: those of the edge e in dfe[ doff[ e ] , doff[ e + 1 ] )
 std::vector< std::uint32_t > dfe;
 std::vector< std::size_t > doff;
 if( o.groups && run ) {
  doff.reserve( edges.size() + 1 );
  doff.push_back( 0 );
  for( const auto & [ s , t ] : edges ) {
   const auto [ s0 , s1 ] = m.state_features( s );
   const auto [ t0 , t1 ] = m.state_features( t );
   const auto b0 = dfe.size();
   std::set_symmetric_difference( s0 , s1 , t0 , t1 ,
                                  std::back_inserter( dfe ) );
   std::stable_sort( dfe.begin() + std::ptrdiff_t( b0 ) , dfe.end() ,
                     [ & ]( std::uint32_t x , std::uint32_t y ) {
                      return( m.component( x ) < m.component( y ) );
                      } );
   doff.push_back( dfe.size() );
   }
  }

 // a candidate of phase 1: the edges whose change vector is d modulo V,
 // the edges whose change vector contains it, the first edge and its
 // component (no_group for the whole change vector), and the key
 struct Cand {
  std::uint64_t whole , weight;
  std::uint32_t edge , comp;
  std::uint64_t d;
  };
 // the candidates heaviest by weight, and their values
 std::unordered_map< std::uint64_t , Cand > diff;
 std::vector< Cand > g;
 std::vector< double > gv;
 const auto propose = [ & ]( const detail::Gf2Classes & q ) {
  diff.clear();
  for( std::uint32_t e = 0 ; e < edges.size() ; ++e ) {
   const auto d = q.key[ edges[ e ].first ] ^ q.key[ edges[ e ].second ];
   if( ! d )
    continue;
   auto & x = diff.try_emplace( d , Cand{ 0 , 0 , e ,
                                          FeatureGraph::no_group , d } )
              .first->second;
   ++x.whole;
   ++x.weight;
   if( doff.empty() )
    continue;
   for( auto i = doff[ e ] ; i < doff[ e + 1 ] ; ) {
    const auto cc = m.component( dfe[ i ] );
    std::uint64_t dg = 0;
    for( ; ( i < doff[ e + 1 ] ) && ( m.component( dfe[ i ] ) == cc ) ; ++i )
     dg ^= q.table[ dfe[ i ] ];
    if( dg && ( dg != d ) )
     ++diff.try_emplace( dg , Cand{ 0 , 0 , e , cc , dg } )
       .first->second.weight;
    }
   }
  g.clear();
  g.reserve( diff.size() );
  for( const auto & [ d , x ] : diff )
   g.push_back( x );
  const std::size_t k = std::min( candidates , g.size() );
  std::partial_sort( g.begin() , g.begin() + std::ptrdiff_t( k ) , g.end() ,
                     []( const Cand & a , const Cand & b ) {
                      return( a.weight != b.weight ? a.weight > b.weight :
                              a.edge != b.edge ? a.edge < b.edge :
                              a.comp < b.comp );
                      } );
  g.resize( k );
  const double omega = double( q.outside ) / nedge;
  const auto & cnt = front ? q.fcount : q.count;
  const double coll = double( front ? q.fcollisions : q.collisions );
  gv.assign( k , 0 );
  std::size_t best = k;
  for( std::size_t j = 0 ; j < k ; ++j ) {
   std::uint64_t merged = 0;
   for( const auto & [ key , a ] : cnt )
    if( const auto it = cnt.find( key ^ g[ j ].d ) ; it != cnt.end() )
     merged += a * it->second;
   const double om = omega - double( g[ j ].whole ) / nedge;
   gv[ j ] = front ? fvalue( om , coll + double( merged ) )
                   : value( om , coll + double( merged ) );
   if( ( best == k ) || ( gv[ j ] < gv[ best ] ) )
    best = j;
   }
  return( best );
  };
 // the vector of a candidate
 const auto vector_of = [ & ]( const Cand & x ) {
  std::vector< std::uint32_t > delta;
  if( x.comp == FeatureGraph::no_group ) {
   const auto [ s , t ] = edges[ x.edge ];
   const auto [ s0 , s1 ] = m.state_features( s );
   const auto [ t0 , t1 ] = m.state_features( t );
   std::set_symmetric_difference( s0 , s1 , t0 , t1 ,
                                  std::back_inserter( delta ) );
   }
  else
   for( auto i = doff[ x.edge ] ; i < doff[ x.edge + 1 ] ; ++i )
    if( m.component( dfe[ i ] ) == x.comp )
     delta.push_back( dfe[ i ] );
  std::sort( delta.begin() , delta.end() );
  return( delta );
  };

 // phase 1: the subspace, the best one met if past the local minima
 double cur = run ? value_of( cl ) : 0;
 out.start_value = cur;
 std::vector< std::vector< std::uint32_t > > added , best_added;
 Gf2Basis best_basis = basis;
 double best_cur = cur;
 for( std::size_t since = 0 ; run ; ) {
  const std::size_t j = propose( cl );
  if( j == g.size() )
   break;
  if( ! ( gv[ j ] < cur ) && ( since >= o.beyond ) )
   break;
  auto delta = vector_of( g[ j ] );
  if( ! basis.insert( delta ) )
   break;                       // a key collision, probability 2^-64
  added.push_back( std::move( delta ) );
  cl = detail::gf2_classes( m , basis , cseed );
  cur = value_of( cl );
  if( o.beyond == 0 )
   continue;
  if( cur < best_cur ) {
   best_cur = cur;
   best_basis = basis;
   best_added = added;
   since = 0;
   }
  else
   ++since;
  }
 if( ( o.beyond > 0 ) && ( added.size() != best_added.size() ) ) {
  basis = std::move( best_basis );
  added = std::move( best_added );
  cl = detail::gf2_classes( m , basis , cseed );
  cur = best_cur;
  }

 // the local search: one vector of phase 1 removed, and possibly the
 // best candidate added in its place, while the value decreases
 for( std::size_t left = run ? o.local : 0 , i = 0 ;
      ( left > 0 ) && ( i < added.size() ) ; ++i , --left ) {
  Gf2Basis b = base;
  for( std::size_t k = 0 ; k < added.size() ; ++k )
   if( k != i )
    b.insert( added[ k ] );
  auto q = detail::gf2_classes( m , b , cseed );
  double v = value_of( q );
  std::vector< std::uint32_t > in;
  if( const std::size_t j = propose( q ) ;
      ( j < g.size() ) && ( gv[ j ] < v ) ) {
   in = vector_of( g[ j ] );
   v = gv[ j ];
   }
  if( ! ( v < cur * ( 1 - 1e-12 ) ) )
   continue;
  added.erase( added.begin() + std::ptrdiff_t( i ) );
  if( ! in.empty() && b.insert( in ) )
   added.push_back( std::move( in ) );
  basis = std::move( b );
  cl = detail::gf2_classes( m , basis , cseed );
  cur = value_of( cl );
  i = std::size_t( -1 );        // from the first vector again
  }
 out.value = cur;

 out.rank = basis.rank();
 out.basis = basis;
 out.estimate = detail::linear_estimate( m , cl , p );
 out.table = kernel_table( n , basis , seed );
 const double sg = std::sqrt( out.estimate.sigma2 );
 const double alpha = c * ( 1 + z * sg );
 const double beta = sg > 0 ? ( 1 + c * out.estimate.co ) * z / ( 2 * sg )
                            : 0;
 out.psi_mean = out.psi = alpha * out.estimate.co +
                          beta * out.estimate.sigma2;
 if( ( p < 2 ) || ( ! std::has_single_bit( p ) ) || ( p > ( 1u << 16 ) ) ||
     ( ne == 0 ) || ( nedge == 0 ) )
  return( out );

 // phase 2: the rows of the owner; the conditional expectation of psi
 // given the rows chosen, rem rows being still uniform, the cut edges cut,
 // the others outside V ou and the squares of the groups of the prefixes sq
 const unsigned b = unsigned( std::countr_zero( p ) );
 const double coll = double( cl.collisions );
 const auto cond = [ & ]( double cut , double ou , double sq ,
                          unsigned rem ) {
  const double q = std::ldexp( 1.0 , -int( rem ) );
  return( alpha * ( cut + ( 1 - q ) * ou ) / nedge +
          beta * ( pp / ( ne * ne ) * ( coll + q * ( sq - coll ) ) - 1 ) );
  };
 const std::size_t ns = cl.key.size();
 std::vector< std::uint32_t > pre( ns , 0 );
 std::vector< std::uint64_t > kq( ns ) , best_t;
 std::uint64_t cut = 0 , ou = cl.outside;
 double sq = ne * ne;
 out.psi_mean = cond( 0 , double( ou ) , sq , b );
 for( unsigned r = 0 ; r < b ; ++r ) {
  const double cur = cond( double( cut ) , double( ou ) , sq , b - r );
  double best_v = std::numeric_limits< double >::infinity();
  unsigned best_j = 0;
  std::uint64_t best_cut = 0 , best_ou = 0;
  double best_sq = 0;
  std::vector< std::uint64_t > size( std::size_t( 2 ) << r );
  for( std::uint64_t q = 0 ; q < 16 ; ++q ) {
   const auto tq = kernel_table( n , basis , ADS::splitmix64(
                    cseed + 1 + 16 * r + q ) , ~std::uint64_t( 0 ) );
   for( std::size_t k = 0 ; k < ns ; ++k ) {
    std::uint64_t y = 0;
    for( auto [ i , e ] = m.state_features( k ) ; i != e ; ++i )
     y ^= tq[ *i ];
    kq[ k ] = y;
    }
   bool better = false;
   for( unsigned j = 0 ; j < 64 ; ++j ) {
    std::fill( size.begin() , size.end() , 0 );
    for( std::size_t k = 0 ; k < m.num_expanded() ; ++k )
     ++size[ 2 * pre[ k ] + ( ( kq[ k ] >> j ) & 1 ) ];
    double s2 = 0;
    for( std::uint64_t a : size )
     s2 += double( a ) * double( a );
    std::uint64_t ct = cut , o = 0;
    for( const auto & [ s , t ] : edges )
     if( pre[ s ] == pre[ t ] ) {
      if( ( ( kq[ s ] ^ kq[ t ] ) >> j ) & 1 )
       ++ct;
      else
       o += cl.key[ s ] != cl.key[ t ];
      }
    if( const double v = cond( double( ct ) , double( o ) , s2 ,
                               b - r - 1 ) ; v < best_v ) {
     best_v = v;
     best_j = j;
     best_cut = ct;
     best_ou = o;
     best_sq = s2;
     better = true;
     }
    }
   if( better )
    best_t = tq;
   if( best_v <= cur + 1e-12 * ( 1 + std::abs( cur ) ) )
    break;
   }
  if( best_v > cur + 1e-12 * ( 1 + std::abs( cur ) ) )
   out.capped = true;
  // the row r of the key is the bit 63 - r of the entries
  const std::uint64_t bit = std::uint64_t( 1 ) << ( 63 - r );
  for( std::size_t x = 0 ; x < n ; ++x )
   out.table[ x ] = ( out.table[ x ] & ~bit ) |
                    ( ( ( best_t[ x ] >> best_j ) & 1 ) << ( 63 - r ) );
  for( std::size_t k = 0 ; k < ns ; ++k ) {
   std::uint64_t y = 0;
   for( auto [ i , e ] = m.state_features( k ) ; i != e ; ++i )
    y ^= best_t[ *i ];
   pre[ k ] = 2 * pre[ k ] + std::uint32_t( ( y >> best_j ) & 1 );
   }
  cut = best_cut;
  ou = best_ou;
  sq = best_sq;
  }
 out.rows = b;
 out.psi = cond( double( cut ) , double( ou ) , sq , 0 );
 return( out );
 }

/*--------------------------------------------------------------------------*/
/// the names of the distributions among which auto_distribution() chooses
/** Each method of this header, the ones with a parameter at a few values
 * around the default [see make_distribution()]. */

inline const std::vector< std::string > & auto_distribution_names( void ) {
 static const std::vector< std::string > n = {
  "Z" , "GAZ" , "GRAZ" , "GRAZS" , "GRAZE" , "FAZ:0.1" , "FAZ:0.3" ,
  "FAZ:0.5" ,
  "OZ:0.1" , "OZ:0.2" , "OZ:0.3" , "DAHDA:0.2" , "DAHDA:0.3" , "DAHDA:0.5" ,
  "AHDA:100" , "AHDA:1000" , "AHDA:10000" , "KZ" , "KZ:GRAZS" ,
  "KZ:GRAZE" , "KZ:DAHDA" , "CZ" , "CZ:GRAZS" };
 return( n );
 }

/*--------------------------------------------------------------------------*/
/// the distribution of the given name built on m
/** The names are Z (Zobrist hashing), GAZ (greedy_abstraction()), GRAZ
 * (sparsest_cut_abstraction() by the sparsity of the paper), GRAZS (by the
 * sparsity with the weights of the sample), GRAZE (by efficiency, with the
 * cost c of a message), FAZ (fluency_abstraction(), 0.3 of the groups
 * ignored), OZ (operator_table(), 0.2 of the operators), OZP (the same as
 * in the paper, all the operators by default), DAHDA
 * (dynamic_state_abstraction(), 0.3 of the features) and AHDA
 * (state_abstraction(), at most 1000 abstract states), the last five
 * followed, if they are not at their default, by a colon and the
 * parameter, e.g., OZ:0.1 or AHDA:100, KZ (kernel_selection_table()
 * for p workers, from Zobrist hashing), CZ (coded_kernel() for p
 * workers, from Zobrist hashing), CZG (the same with the projections on
 * the components), CZO (CZG with the boxes of the open paths) and CZT (CZO
 * with the collisions of the frontier, 16 steps past the local minima and
 * 32 evaluations of local search) [see CodedKernelOptions], each of the
 * last five also followed by a colon and GAZ, GRAZ, GRAZS, GRAZE, FAZ or
 * DAHDA, to start from the subspace of that projection (at its default);
 * the table is drawn from the seed.
 * Throws std::invalid_argument on an unknown name. */

template< FeatureDomain D >
[[nodiscard]] TableZobristDistribution< D > make_distribution(
 const FeatureModel< D > & m , const std::string & name , double c = 1 ,
 std::uint64_t seed = 1 , unsigned p = 8 ) {
 const D & d = m.domain();
 const auto colon = name.find( ':' );
 const std::string base = name.substr( 0 , colon );
 const auto par = [ & ]( double dflt ) {
  return( colon == std::string::npos ? dflt
                                     : std::stod( name.substr( colon + 1 ) ) );
  };
 if( base == "Z" )
  return( TableZobristDistribution< D >(
           d , FeatureAbstraction::identity( m.num_features() ) , seed ,
           name ) );
 if( base == "GAZ" )
  return( TableZobristDistribution< D >( d , greedy_abstraction( m ) , seed ,
                                         name ) );
 if( base == "GRAZ" )
  return( TableZobristDistribution< D >( d , sparsest_cut_abstraction( m ) ,
                                         seed , name ) );
 if( base == "GRAZS" )
  return( TableZobristDistribution< D >(
           d , sparsest_cut_abstraction( m , CutObjective::sampled_sparsity ) ,
           seed , name ) );
 if( base == "GRAZE" )
  return( TableZobristDistribution< D >(
           d , sparsest_cut_abstraction( m , CutObjective::efficiency , c ) ,
           seed , name ) );
 if( base == "FAZ" )
  return( TableZobristDistribution< D >(
           d , fluency_abstraction( m , par( 0.3 ) ) , seed , name ) );
 if( base == "OZ" )
  return( TableZobristDistribution< D >(
           d , operator_table( m , par( 0.2 ) , seed ) , name ) );
 // the projection named after the colon, the start of KZ and CZ
 const auto start = [ & ]( void ) {
  const std::string from = name.substr( colon + 1 );
  if( from == "GAZ" )
   return( greedy_abstraction( m ) );
  if( from == "GRAZ" )
   return( sparsest_cut_abstraction( m ) );
  if( from == "GRAZS" )
   return( sparsest_cut_abstraction( m , CutObjective::sampled_sparsity ) );
  if( from == "GRAZE" )
   return( sparsest_cut_abstraction( m , CutObjective::efficiency , c ) );
  if( from == "FAZ" )
   return( fluency_abstraction( m ) );
  if( from == "DAHDA" )
   return( dynamic_state_abstraction( m ) );
  throw( std::invalid_argument( "make_distribution: no start " + from ) );
  };
 if( base == "KZ" ) {
  if( colon == std::string::npos )
   return( TableZobristDistribution< D >(
            d , kernel_selection_table( m , p , c , seed ) , name ) );
  const FeatureAbstraction a = start();
  return( TableZobristDistribution< D >(
           d , kernel_selection_table( m , p , c , seed , 1024 , &a ) ,
           name ) );
  }
 if( ( base == "CZ" ) || ( base == "CZG" ) || ( base == "CZO" ) ||
     ( base == "CZT" ) ) {
  CodedKernelOptions o;
  o.groups = base != "CZ";
  o.ordinal = ( base == "CZO" ) || ( base == "CZT" );
  if( base == "CZT" ) {
   o.frontier = true;
   o.beyond = 16;
   o.local = 32;
   }
  if( colon == std::string::npos )
   return( TableZobristDistribution< D >(
            d , coded_kernel( m , p , c , seed , nullptr , 0 , 16 , o ).table ,
            name ) );
  const FeatureAbstraction a = start();
  return( TableZobristDistribution< D >(
           d , coded_kernel( m , p , c , seed , &a , 0 , 16 , o ).table ,
           name ) );
  }
 if( base == "OZP" )
  return( TableZobristDistribution< D >(
           d , operator_table( m , par( 1 ) , seed , true ) , name ) );
 if( base == "AHDA" )
  return( TableZobristDistribution< D >(
           d , state_abstraction( m , std::size_t( par( 1000 ) ) ) , seed ,
           name ) );
 if( base == "DAHDA" )
  return( TableZobristDistribution< D >(
           d , dynamic_state_abstraction( m , par( 0.3 ) ) , seed , name ) );
 throw( std::invalid_argument( "make_distribution: unknown distribution " +
                               name ) );
 }

/*--------------------------------------------------------------------------*/
/// the distribution of largest estimated efficiency among p workers
/** Builds every distribution of auto_distribution_names() on m, adds those
 * in \p extra, estimates each one on the sample of m [see
 * FeatureModel::estimate()] with c the cost of sending a node relative to
 * that of generating it, and returns the one of largest estimated
 * efficiency (the first on ties), named "auto:" and its name; if \p est
 * is not nullptr, it receives its estimate. The choice rests on the
 * correlation of the estimated with the actual efficiency that Jinnai and
 * Fukunaga (JAIR 2017, section 5.2.1) find; besides choosing the method,
 * it tunes the fraction of FAZHDA*, OZHDA* and DAHDA*, which the paper
 * fixes once for all the instances. */

template< FeatureDomain D >
[[nodiscard]] TableZobristDistribution< D > auto_distribution(
 const FeatureModel< D > & m , unsigned p , double c = 1 ,
 const std::vector< TableZobristDistribution< D > > & extra = {} ,
 DistributionEstimate * est = nullptr , std::uint64_t seed = 1 ) {
 std::vector< TableZobristDistribution< D > > cand;
 for( const auto & n : auto_distribution_names() )
  cand.push_back( make_distribution( m , n , c , seed , p ) );
 for( const auto & x : extra )
  cand.push_back( x );
 std::size_t best = 0;
 DistributionEstimate be;
 for( std::size_t k = 0 ; k < cand.size() ; ++k ) {
  const auto e = m.estimate( cand[ k ] , p , c );
  if( ( k == 0 ) || ( e.efficiency > be.efficiency ) ) {
   best = k;
   be = e;
   }
  }
 if( est )
  *est = be;
 return( TableZobristDistribution< D >( m.domain() , cand[ best ].table() ,
                                        "auto:" + cand[ best ].name() ) );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_AutoDistribution */

/*--------------------------------------------------------------------------*/
/*---------------------- End File AutoDistribution.h -----------------------*/
/*--------------------------------------------------------------------------*/
