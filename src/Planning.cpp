/*--------------------------------------------------------------------------*/
/*---------------------------- File Planning.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the class PlanningBase: the packing of the variables,
 * the successor generator, the codes of the operators and the
 * abstractions of a Planning domain.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Università di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- IMPLEMENTATION -----------------------------*/
/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <array>

#include <bit>

#include <iterator>

#include <map>

#include <numeric>

#include <stdexcept>

#include <string>

#include <utility>

#include "PBeFS/astar/Planning.h"

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

using namespace PBeFS_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

PlanningHeuristic PBeFS_di_unipi_it::planning_heuristic(
                                                    const std::string & n )
{
 if( n == "blind" )
  return( PlanningHeuristic::blind );
 if( n == "goalcount" )
  return( PlanningHeuristic::goal_count );
 if( n == "hmax" )
  return( PlanningHeuristic::hmax );
 if( n == "hadd" )
  return( PlanningHeuristic::hadd );
 if( n == "hff" )
  return( PlanningHeuristic::hff );
 if( n == "pdb" )
  return( PlanningHeuristic::pdb );
 if( n == "lmcut" )
  return( PlanningHeuristic::lmcut );
 if( n == "mas" )
  return( PlanningHeuristic::mas );
 if( n == "cegar" )
  return( PlanningHeuristic::cegar );
 if( n == "cegaradd" )
  return( PlanningHeuristic::cegar_add );
 throw( std::invalid_argument( "planning_heuristic: unknown heuristic " +
                               n ) );
 }

/*--------------------------------------------------------------------------*/

namespace {

using Fact = SASTask::Fact;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the node of the generator for the operators of items, each with the
// index of its next precondition to test, appended to gen

struct GenBuilder {

 const std::vector< std::vector< Fact > > & pre;
 const std::vector< int > & range;
 std::vector< int > var;
 std::vector< std::vector< std::uint32_t > > ops;
 std::vector< std::vector< int > > child;
 std::vector< int > dont_care;

 int build( std::vector< std::pair< std::uint32_t , std::size_t > > items ) {
  const int n = int( var.size() );
  var.push_back( -1 );
  ops.emplace_back();
  child.emplace_back();
  dont_care.push_back( -1 );
  int v = -1;
  for( const auto & [ o , k ] : items )
   if( k == pre[ o ].size() )
    ops[ std::size_t( n ) ].push_back( o );
   else
    if( ( v < 0 ) || ( pre[ o ][ k ].var < v ) )
     v = pre[ o ][ k ].var;
  if( v < 0 )
   return( n );
  var[ std::size_t( n ) ] = v;
  std::vector< std::vector< std::pair< std::uint32_t , std::size_t > > >
   by( static_cast< std::size_t >( range[ std::size_t( v ) ] ) );
  std::vector< std::pair< std::uint32_t , std::size_t > > rest;
  for( const auto & [ o , k ] : items )
   if( k < pre[ o ].size() ) {
    if( pre[ o ][ k ].var == v )
     by[ std::size_t( pre[ o ][ k ].val ) ].emplace_back( o , k + 1 );
    else
     rest.emplace_back( o , k );
    }
  std::vector< int > c( by.size() , -1 );
  for( std::size_t d = 0 ; d < by.size() ; ++d )
   if( ! by[ d ].empty() )
    c[ d ] = build( std::move( by[ d ] ) );
  child[ std::size_t( n ) ] = std::move( c );
  if( ! rest.empty() )
   dont_care[ std::size_t( n ) ] = build( std::move( rest ) );
  return( n );
  }

 };  // end( struct( GenBuilder ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the edges of the projection of the task onto vars, in both directions,
// as a list of neighbors per abstract state; mult are the multipliers of
// vars; if max_out is not nullptr, the largest number of successors of an
// abstract state, the edges taken in their direction, is written there

std::vector< std::vector< std::uint32_t > > abstract_graph(
                        const SASTask & t ,
                        const std::vector< std::vector< Fact > > & pre ,
                        const std::vector< int > & vars ,
                        const std::vector< std::size_t > & mult ,
                        std::size_t size , std::size_t * max_out )
{
 std::vector< int > where( t.num_vars() , -1 );
 for( std::size_t k = 0 ; k < vars.size() ; ++k )
  where[ std::size_t( vars[ k ] ) ] = int( k );
 std::vector< std::vector< std::uint32_t > > g( size );
 std::vector< int > fixed( vars.size() ) , x( vars.size() );
 for( std::size_t o = 0 ; o < t.ops.size() ; ++o ) {
  bool moves = false;
  for( const auto & e : t.ops[ o ].effects )
   moves = moves || ( where[ std::size_t( e.var ) ] >= 0 );
  if( ! moves )
   continue;
  std::fill( fixed.begin() , fixed.end() , -1 );
  for( const auto & p : pre[ o ] )
   if( where[ std::size_t( p.var ) ] >= 0 )
    fixed[ std::size_t( where[ std::size_t( p.var ) ] ) ] = p.val;
  // every abstract state matching the preconditions, as an odometer
  for( std::size_t k = 0 ; k < vars.size() ; ++k )
   x[ k ] = fixed[ k ] >= 0 ? fixed[ k ] : 0;
  for( ; ; ) {
   std::size_t b = 0 , c = 0;
   for( std::size_t k = 0 ; k < vars.size() ; ++k )
    b += std::size_t( x[ k ] ) * mult[ k ];
   c = b;
   for( const auto & e : t.ops[ o ].effects ) {
    const int k = where[ std::size_t( e.var ) ];
    if( k >= 0 )
     c = c - std::size_t( x[ std::size_t( k ) ] ) * mult[ std::size_t( k ) ]
         + std::size_t( e.post ) * mult[ std::size_t( k ) ];
    }
   if( c != b )
    g[ b ].push_back( std::uint32_t( c ) );
   std::size_t k = 0;
   for( ; k < vars.size() ; ++k ) {
    if( fixed[ k ] >= 0 )
     continue;
    if( ++x[ k ] < t.range[ std::size_t( vars[ k ] ) ] )
     break;
    x[ k ] = 0;
    }
   if( k == vars.size() )
    break;
   }
  }
 for( auto & x : g ) {
  std::sort( x.begin() , x.end() );
  x.erase( std::unique( x.begin() , x.end() ) , x.end() );
  }
 if( max_out ) {
  *max_out = 0;
  for( const auto & x : g )
   *max_out = std::max( *max_out , x.size() );
  return( g );
  }
 // undirected, the predecessors of a node being among its successors
 for( std::size_t b = 0 ; b < size ; ++b )
  for( std::size_t k = 0 , m = g[ b ].size() ; k < m ; ++k )
   g[ g[ b ][ k ] ].push_back( std::uint32_t( b ) );
 for( auto & s : g ) {
  std::sort( s.begin() , s.end() );
  s.erase( std::unique( s.begin() , s.end() ) , s.end() );
  }
 return( g );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the word, the first bit and the bits of the field of each variable, the
// fields filling the words in the order of the variables, none across two
// words; returns the number of words

std::size_t fields( const SASTask & t , std::vector< std::uint32_t > & word ,
                    std::vector< std::uint32_t > & shift ,
                    std::vector< std::uint32_t > & bits )
{
 std::uint32_t w = 0 , used = 0;
 for( std::size_t v = 0 ; v < t.num_vars() ; ++v ) {
  const auto b = std::uint32_t( std::max( 1 , int( std::bit_width(
                    unsigned( t.range[ v ] - 1 ) ) ) ) );
  if( used + b > 64 ) {
   ++w;
   used = 0;
   }
  word.push_back( w );
  shift.push_back( used );
  bits.push_back( b );
  used += b;
  }
 return( std::size_t( w ) + 1 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// true if the operator b is an inverse of the operator a

bool inverse( const SASTask & t , const std::vector< std::vector< Fact > > &
              pre , std::size_t a , std::size_t b )
{
 const auto & ea = t.ops[ a ].effects;
 const auto & eb = t.ops[ b ].effects;
 if( ea.size() != eb.size() )
  return( false );
 for( const auto & x : ea ) {
  if( x.pre < 0 )
   return( false );
  const auto y = std::find_if( eb.begin() , eb.end() ,
                               [ & ]( const auto & e ) {
                                return( e.var == x.var );
                                } );
  if( ( y == eb.end() ) || ( y->post != x.pre ) )
   return( false );
  }
 // the preconditions of b hold after a
 for( const auto & p : pre[ b ] ) {
  const auto x = std::find_if( ea.begin() , ea.end() ,
                               [ & ]( const auto & e ) {
                                return( e.var == p.var );
                                } );
  if( x != ea.end() ) {
   if( x->post != p.val )
    return( false );
   continue;
   }
  const bool known = std::any_of( pre[ a ].begin() , pre[ a ].end() ,
                                  [ & ]( const Fact & q ) {
                                   return( ( q.var == p.var ) &&
                                           ( q.val == p.val ) );
                                   } );
  if( ! known )
   return( false );
  }
 return( true );
 }

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS PlanningBase --------------------------*/
/*--------------------------------------------------------------------------*/

std::size_t PlanningBase::words_for( const SASTask & t )
{
 std::vector< std::uint32_t > w , s , b;
 return( fields( t , w , s , b ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

PlanningBase::PlanningBase( SASTask task , const PlanningOptions & o ,
                            std::size_t max_words )
 : p_task( std::make_shared< const SASTask >( std::move( task ) ) ) ,
   f_heuristic( o.heuristic ) , f_external( o.external )
{
 if( ( f_heuristic == PlanningHeuristic::external ) && ( ! f_external ) )
  throw( std::invalid_argument( "PlanningBase: the external heuristic has "
                                "no function" ) );
 const SASTask & t = *p_task;
 p_strips = std::make_shared< const StripsTask >( t );
 const std::size_t n = t.num_vars();
 if( std::uint64_t( t.ops.size() ) >= ( std::uint64_t( 1 ) << 32 ) )
  throw( std::invalid_argument( "PlanningBase: too many operators" ) );

 // the fields of the variables, none across two words
 std::vector< std::uint32_t > bits;
 f_words = fields( t , v_word , v_shift , bits );
 v_word_vars.resize( f_words );
 for( std::size_t v = 0 ; v < n ; ++v ) {
  v_mask.push_back( ( std::uint64_t( 1 ) << bits[ v ] ) - 1 );
  v_word_vars[ v_word[ v ] ].push_back( int( v ) );
  }
 if( f_words > max_words )
  throw( std::invalid_argument( "PlanningBase: the state needs " +
                                std::to_string( f_words ) +
                                " words, more than " +
                                std::to_string( max_words ) ) );
 v_init.assign( f_words , 0 );
 for( std::size_t v = 0 ; v < n ; ++v )
  v_init[ v_word[ v ] ] |= std::uint64_t( t.init[ v ] ) << v_shift[ v ];

 // the operators: preconditions, effects, costs
 std::vector< std::vector< Fact > > pre( t.ops.size() );
 v_eff_first.push_back( 0 );
 for( std::size_t a = 0 ; a < t.ops.size() ; ++a ) {
  pre[ a ] = t.preconditions( a );
  for( std::size_t k = 1 ; k < pre[ a ].size() ; ++k )
   if( pre[ a ][ k ].var == pre[ a ][ k - 1 ].var )
    throw( std::invalid_argument( "PlanningBase: the operator " +
                                  t.ops[ a ].name + " asks two values of "
                                  "a variable" ) );
  for( std::size_t k = 0 ; k < t.ops[ a ].effects.size() ; ++k )
   for( std::size_t i = 0 ; i < k ; ++i )
    if( t.ops[ a ].effects[ i ].var == t.ops[ a ].effects[ k ].var )
     throw( std::invalid_argument( "PlanningBase: the operator " +
                                   t.ops[ a ].name + " writes a variable "
                                   "twice" ) );
  for( const auto & e : t.ops[ a ].effects ) {
   v_eff_var.push_back( std::uint32_t( e.var ) );
   v_eff_post.push_back( std::uint64_t( e.post ) );
   }
  v_eff_first.push_back( std::uint32_t( v_eff_var.size() ) );
  v_cost.push_back( t.ops[ a ].cost );
  }

 // the successor generator
 {
  GenBuilder b{ pre , t.range , {} , {} , {} , {} };
  std::vector< std::pair< std::uint32_t , std::size_t > > all;
  for( std::size_t a = 0 ; a < t.ops.size() ; ++a )
   all.emplace_back( std::uint32_t( a ) , 0 );
  b.build( std::move( all ) );
  for( std::size_t x = 0 ; x < b.var.size() ; ++x ) {
   GenNode g;
   g.var = b.var[ x ];
   g.ops_begin = std::uint32_t( v_gen_ops.size() );
   v_gen_ops.insert( v_gen_ops.end() , b.ops[ x ].begin() ,
                     b.ops[ x ].end() );
   g.ops_end = std::uint32_t( v_gen_ops.size() );
   g.child_begin = std::uint32_t( v_gen_child.size() );
   v_gen_child.insert( v_gen_child.end() , b.child[ x ].begin() ,
                       b.child[ x ].end() );
   g.dont_care = b.dont_care[ x ];
   v_gen.push_back( g );
   }
  }

 // the codes of the operators with an inverse, and their inverses
 {
  std::vector< std::vector< std::uint32_t > > inv;
  v_code.assign( t.ops.size() , no_op );
  // the operators by the sorted variables of their effects
  std::vector< std::pair< std::vector< int > , std::uint32_t > > key;
  for( std::size_t a = 0 ; a < t.ops.size() ; ++a ) {
   std::vector< int > vs;
   for( const auto & e : t.ops[ a ].effects )
    vs.push_back( e.var );
   std::sort( vs.begin() , vs.end() );
   key.emplace_back( std::move( vs ) , std::uint32_t( a ) );
   }
  std::sort( key.begin() , key.end() );
  for( std::size_t a = 0 ; ( a < t.ops.size() ) && ( inv.size() < no_op ) ;
       ++a ) {
   std::vector< int > vs;
   for( const auto & e : t.ops[ a ].effects )
    vs.push_back( e.var );
   std::sort( vs.begin() , vs.end() );
   auto it = std::lower_bound( key.begin() , key.end() ,
                               std::pair( vs , std::uint32_t( 0 ) ) );
   std::vector< std::uint32_t > l;
   for( ; ( it != key.end() ) && ( it->first == vs ) ; ++it )
    if( inverse( t , pre , a , it->second ) )
     l.push_back( it->second );
   if( l.empty() )
    continue;
   v_code[ a ] = std::uint8_t( inv.size() );
   inv.push_back( std::move( l ) );
   }
  v_inv_first.push_back( 0 );
  for( const auto & l : inv ) {
   v_inv.insert( v_inv.end() , l.begin() , l.end() );
   v_inv_first.push_back( std::uint32_t( v_inv.size() ) );
   }
  }

 // the abstract features: GreedyAFG on the variables but the fraction
 // ignored of largest fluency
 {
  std::vector< std::size_t > changes( n , 0 );
  for( const auto & op : t.ops )
   for( const auto & e : op.effects )
    if( e.pre != e.post )
     ++changes[ std::size_t( e.var ) ];
  std::vector< std::size_t > order( n );
  for( std::size_t v = 0 ; v < n ; ++v )
   order[ v ] = v;
  std::stable_sort( order.begin() , order.end() ,
                    [ & ]( std::size_t a , std::size_t b ) {
                     return( changes[ a ] > changes[ b ] );
                     } );
  std::vector< char > ignored( n , 0 );
  const auto ni = std::size_t( std::clamp( o.ignored , 0.0 , 1.0 ) *
                               double( n ) );
  for( std::size_t k = 0 ; k < ni ; ++k )
   ignored[ order[ k ] ] = 1;
  v_fact_var.resize( std::size_t( p_strips->num_facts ) );
  for( std::size_t v = 0 ; v < n ; ++v )
   for( int d = 0 ; d < t.range[ v ] ; ++d )
    v_fact_var[ std::size_t( p_strips->offset[ v ] + d ) ] = v;
  v_abstract.assign( std::size_t( p_strips->num_facts ) , 0 );
  f_num_abstract = 1;                     // 0 for the ignored variables
  for( std::size_t v = 0 ; v < n ; ++v ) {
   if( ignored[ v ] )
    continue;
   const auto r = std::size_t( t.range[ v ] );
   const auto off = std::size_t( p_strips->offset[ v ] );
   // the undirected domain transition graph, without repeated edges
   std::vector< std::vector< char > > edge( r , std::vector< char >( r , 0 ) );
   for( const auto & op : t.ops )
    for( const auto & e : op.effects )
     if( e.var == int( v ) )
      for( std::size_t d = 0 ; d < r ; ++d )
       if( ( ( e.pre < 0 ) || ( std::size_t( e.pre ) == d ) ) &&
           ( d != std::size_t( e.post ) ) )
        edge[ d ][ std::size_t( e.post ) ] =
         edge[ std::size_t( e.post ) ][ d ] = 1;
   std::vector< std::size_t > deg( r , 0 );
   for( std::size_t d = 0 ; d < r ; ++d )
    for( std::size_t x = 0 ; x < r ; ++x )
     deg[ d ] += std::size_t( edge[ d ][ x ] );
   // S1: the value of least degree, then the value with the most edges
   // into S1, until S1 holds half of the values; S2: the others
   std::vector< char > in1( r , 0 );
   std::size_t first = 0;
   for( std::size_t d = 1 ; d < r ; ++d )
    if( deg[ d ] < deg[ first ] )
     first = d;
   in1[ first ] = 1;
   for( std::size_t size1 = 1 ; 2 * size1 < r ; ++size1 ) {
    std::size_t best = r , best_links = 0;
    for( std::size_t d = 0 ; d < r ; ++d ) {
     if( in1[ d ] )
      continue;
     std::size_t links = 0;
     for( std::size_t x = 0 ; x < r ; ++x )
      links += std::size_t( in1[ x ] && edge[ d ][ x ] );
     if( ( best == r ) || ( links > best_links ) ) {
      best = d;
      best_links = links;
      }
     }
    in1[ best ] = 1;
    }
   for( std::size_t d = 0 ; d < r ; ++d )
    v_abstract[ off + d ] = f_num_abstract + ( in1[ d ] ? 0 : 1 );
   f_num_abstract += 2;
   }
  }

 // the nblocks, built at their first use
 p_nb = std::make_shared< NBlocks >();
 p_nb->max_nblocks = o.max_nblocks;
 p_nb->max_facts = o.nblock_facts;

 // the blocks, each exchange of two adjacent objects checked; then the
 // symmetries: the generators given, or those of bliss, all checked, less
 // those within the group of the blocks; before the heuristic, which may
 // depend on them
 if( ! o.blocks.empty() ) {
  p_blocks = std::make_shared< const ObjectBlocks >( t.range , o.blocks );
  const ObjectBlocks & x = *p_blocks;
  std::vector< std::vector< int > > perm( x.num_blocks() );
  for( std::size_t b = 0 ; b < x.num_blocks() ; ++b ) {
   perm[ b ].resize( x.size( b ) );
   std::iota( perm[ b ].begin() , perm[ b ].end() , 0 );
   }
  for( std::size_t b = 0 ; b < x.num_blocks() ; ++b )
   for( std::size_t k = 0 ; k + 1 < x.size( b ) ; ++k ) {
    std::swap( perm[ b ][ k ] , perm[ b ][ k + 1 ] );
    PlanningSymmetry g;
    x.permutation( perm , g.var , g.val );
    std::swap( perm[ b ][ k ] , perm[ b ][ k + 1 ] );
    if( ! is_symmetry( g ) )
     throw( std::invalid_argument( "PlanningBase: the objects of a block "
                                   "are not interchangeable" ) );
    }
  }
 if( o.symmetries || p_blocks ) {
  auto gens = o.symmetries ? ( o.generators.empty() ? find_symmetries( t )
                                                    : o.generators )
                           : std::vector< PlanningSymmetry >{};
  const PlanningSymmetry id = identity();
  std::vector< PlanningSymmetry > kept;
  for( auto & g : gens ) {
   if( ! is_symmetry( g ) )
    throw( std::invalid_argument( "PlanningBase: a generator is not a "
                                  "symmetry of the task" ) );
   if( ( ( g.var != id.var ) || ( g.val != id.val ) ) &&
       ! ( p_blocks && p_blocks->contains( g.var , g.val ) ) )
    kept.push_back( std::move( g ) );
   }
  if( ! kept.empty() || p_blocks )
   p_sym = std::make_shared< const std::vector< PlanningSymmetry > >(
                                                       std::move( kept ) );
  }

 // the heuristic
 switch( f_heuristic ) {
  case( PlanningHeuristic::hmax ):
   p_relaxed = std::make_shared< const RelaxedHeuristic >(
                *p_strips , RelaxedHeuristic::Kind::hmax );
   break;
  case( PlanningHeuristic::hadd ):
   p_relaxed = std::make_shared< const RelaxedHeuristic >(
                *p_strips , RelaxedHeuristic::Kind::hadd );
   break;
  case( PlanningHeuristic::hff ):
   p_relaxed = std::make_shared< const RelaxedHeuristic >(
                *p_strips , RelaxedHeuristic::Kind::hff );
   break;
  case( PlanningHeuristic::lmcut ):
   p_lmcut = std::make_shared< const LMCut >( *p_strips );
   break;
  case( PlanningHeuristic::mas ):
   // with the symmetries, h is computed on canonical states, which need
   // not be reachable from the initial state [see heuristic()]
   p_mas = std::make_shared< const SASMergeAndShrink >( t , o.mas_size ,
                                                        p_sym == nullptr );
   break;
  case( PlanningHeuristic::cegar ):
  case( PlanningHeuristic::cegar_add ): {
   SASCartesianAbstraction::Limits l;
   l.max_states = o.cegar_size;
   l.max_time = o.cegar_time;
   if( f_heuristic == PlanningHeuristic::cegar )
    p_cegar = std::make_shared< const SASCartesianAbstraction >( t , l );
   else
    p_cegar_add = std::make_shared< const SASAdditiveCartesian >( t , l );
   break;
   }
  case( PlanningHeuristic::pdb ):
   p_pdb = std::make_shared< const SASPatternDatabase >( t ,
            o.pattern.empty() ? SASPatternDatabase::greedy_pattern(
                                 t , o.pdb_size ) : o.pattern );
   break;
  default:
   break;
  }

 // the stubborn sets: the achievers and the dependers of each fact
 if( o.stubborn_sets ) {
  if( ! ( ( o.stubborn_min_pruned >= 0 ) && ( o.stubborn_min_pruned <= 1 ) ) )
   throw( std::invalid_argument( "PlanningBase: stubborn_min_pruned is not "
                                 "in [ 0 , 1 ]" ) );
  auto ss = std::make_shared< StubbornSets >( o.stubborn_switch_off ,
                                              o.stubborn_min_pruned ,
                                              o.stubborn_after ,
                                              o.stubborn_strict );
  const StripsTask & st = *p_strips;
  const auto csr = [ & ]( auto list , std::vector< std::uint32_t > & first ,
                          std::vector< std::uint32_t > & by ) {
   first.assign( std::size_t( st.num_facts ) + 1 , 0 );
   for( const auto & op : st.ops )
    for( const int f : list( op ) )
     ++first[ std::size_t( f ) + 1 ];
   for( std::size_t f = 0 ; f < std::size_t( st.num_facts ) ; ++f )
    first[ f + 1 ] += first[ f ];
   by.resize( first.back() );
   std::vector< std::uint32_t > next( first.begin() , first.end() - 1 );
   for( std::size_t a = 0 ; a < st.ops.size() ; ++a )
    for( const int f : list( st.ops[ a ] ) )
     by[ next[ std::size_t( f ) ]++ ] = std::uint32_t( a );
   };
  // an effect v := d asking v = d achieves nothing, and is left out
  csr( []( const StripsTask::Operator & op ) {
        std::vector< int > a;
        std::set_difference( op.add.begin() , op.add.end() ,
                             op.pre.begin() , op.pre.end() ,
                             std::back_inserter( a ) );
        return( a ); } , ss->ach_first , ss->ach );
  csr( []( const StripsTask::Operator & op ) { return( op.pre ); } ,
       ss->dep_first , ss->dep );
  p_ss = std::move( ss );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

bool PlanningBase::stubborn( const std::vector< int > & x ,
                             std::vector< std::uint32_t > & out ) const
{
 if( ! stubborn_set( x , out ) )
  return( false );
 // the switch-off, counting the applicable operators until it decides
 if( p_ss->switch_off.counting() ) {
  std::uint64_t all = 0;
  const auto get = [ & ]( int v ) { return( x[ std::size_t( v ) ] ); };
  auto count = [ & ]( std::uint32_t ) { ++all; };
  visit( 0 , get , count );
  p_ss->switch_off.record( all , out.size() );
  }
 return( true );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

bool PlanningBase::stubborn_set( const std::vector< int > & x ,
                                 std::vector< std::uint32_t > & out ) const
{
 out.clear();
 if( ( ! p_ss ) || p_ss->switch_off.off() )
  return( false );
 const StubbornSets & ss = *p_ss;
 const StripsTask & st = *p_strips;
 const auto var = [ & ]( int f ) {
  return( v_fact_var[ std::size_t( f ) ] );
  };
 const auto holds = [ & ]( int f ) {
  const std::size_t v = var( f );
  return( x[ v ] == f - st.offset[ v ] );
  };

 // the false fact of the goal of the first variable
 int g = -1;
 for( const int f : st.goal )
  if( ! holds( f ) ) {
   g = f;
   break;
   }
 if( g < 0 )
  return( false );

 // the marks of the operators and of the facts served, by a stamp
 thread_local std::vector< std::uint32_t > op_mark , ach_mark , dep_mark;
 thread_local std::vector< std::uint32_t > queue;
 thread_local std::uint32_t stamp = 0;
 if( ( op_mark.size() != st.ops.size() ) ||
     ( ach_mark.size() != std::size_t( st.num_facts ) ) ) {
  op_mark.assign( st.ops.size() , 0 );
  ach_mark.assign( std::size_t( st.num_facts ) , 0 );
  dep_mark.assign( std::size_t( st.num_facts ) , 0 );
  }
 if( ++stamp == 0 ) {
  std::fill( op_mark.begin() , op_mark.end() , 0 );
  std::fill( ach_mark.begin() , ach_mark.end() , 0 );
  std::fill( dep_mark.begin() , dep_mark.end() , 0 );
  stamp = 1;
  }
 queue.clear();

 const auto add_op = [ & ]( std::uint32_t a ) {
  if( op_mark[ a ] != stamp ) {
   op_mark[ a ] = stamp;
   queue.push_back( a );
   }
  };
 const auto achievers = [ & ]( int f ) {
  if( ach_mark[ std::size_t( f ) ] != stamp ) {
   ach_mark[ std::size_t( f ) ] = stamp;
   for( auto k = ss.ach_first[ std::size_t( f ) ] ;
        k < ss.ach_first[ std::size_t( f ) + 1 ] ; ++k )
    add_op( ss.ach[ k ] );
   }
  };
 const auto dependers = [ & ]( int f ) {
  if( dep_mark[ std::size_t( f ) ] != stamp ) {
   dep_mark[ std::size_t( f ) ] = stamp;
   for( auto k = ss.dep_first[ std::size_t( f ) ] ;
        k < ss.dep_first[ std::size_t( f ) + 1 ] ; ++k )
    add_op( ss.dep[ k ] );
   }
  };
 // calls h( f' ) for each other value f' of the variable of the fact f
 const auto siblings = [ & ]( int f , const auto & h ) {
  const std::size_t v = var( f );
  const int first = st.offset[ v ];
  for( int d = 0 ; d < p_task->range[ v ] ; ++d )
   if( first + d != f )
    h( first + d );
  };

 achievers( g );
 for( std::size_t i = 0 ; i < queue.size() ; ++i ) {
  const std::uint32_t a = queue[ i ];
  const StripsTask::Operator & op = st.ops[ a ];
  int miss = -1;                       // a false precondition
  for( const int p : op.pre )
   if( ! holds( p ) ) {
    if( miss < 0 )
     miss = p;
    if( ach_mark[ std::size_t( p ) ] == stamp ) {  // quick skip
     miss = p;
     break;
     }
    }
  if( miss >= 0 )
   achievers( miss );
  else {                               // applicable: who interferes
   out.push_back( a );
   for( const int p : op.pre )
    siblings( p , achievers );
   for( const int e : op.add )
    siblings( e , [ & ]( int f ) {
     achievers( f );
     dependers( f );
     } );
   }
  }

 return( true );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::vector< PlanningSymmetry > & PlanningBase::generators( void )
 const noexcept
{
 static const std::vector< PlanningSymmetry > none;
 return( p_sym ? *p_sym : none );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

PlanningSymmetry PlanningBase::identity( void ) const
{
 PlanningSymmetry g;
 const std::size_t n = p_task->num_vars();
 for( std::size_t v = 0 ; v < n ; ++v ) {
  g.var.push_back( int( v ) );
  g.val.emplace_back( std::size_t( p_task->range[ v ] ) );
  for( int d = 0 ; d < p_task->range[ v ] ; ++d )
   g.val.back()[ std::size_t( d ) ] = d;
  }
 return( g );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

PlanningSymmetry PlanningBase::invert( const PlanningSymmetry & g )
{
 PlanningSymmetry h;
 h.var.resize( g.var.size() );
 h.val.resize( g.val.size() );
 for( std::size_t v = 0 ; v < g.var.size() ; ++v ) {
  const auto w = std::size_t( g.var[ v ] );
  h.var[ w ] = int( v );
  h.val[ w ].resize( g.val[ v ].size() );
  for( std::size_t d = 0 ; d < g.val[ v ].size() ; ++d )
   h.val[ w ][ std::size_t( g.val[ v ][ d ] ) ] = int( d );
  }
 return( h );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

PlanningSymmetry PlanningBase::compose( const PlanningSymmetry & a ,
                                        const PlanningSymmetry & b )
{
 PlanningSymmetry c;
 c.var.resize( b.var.size() );
 c.val.resize( b.val.size() );
 for( std::size_t v = 0 ; v < b.var.size() ; ++v ) {
  const auto w = std::size_t( b.var[ v ] );
  c.var[ v ] = a.var[ w ];
  c.val[ v ].resize( b.val[ v ].size() );
  for( std::size_t d = 0 ; d < b.val[ v ].size() ; ++d )
   c.val[ v ][ d ] = a.val[ w ][ std::size_t( b.val[ v ][ d ] ) ];
  }
 return( c );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

std::vector< int > PlanningBase::image( const PlanningSymmetry & g ,
                                        const std::vector< int > & x )
{
 std::vector< int > y( x.size() );
 for( std::size_t v = 0 ; v < x.size() ; ++v )
  y[ std::size_t( g.var[ v ] ) ] = g.val[ v ][ std::size_t( x[ v ] ) ];
 return( y );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

namespace {

// true if g is a structural symmetry of the task t [see
// PlanningBase::is_symmetry()]

bool structural_symmetry( const SASTask & t , const PlanningSymmetry & g )
{
 const std::size_t n = t.num_vars();
 if( ( g.var.size() != n ) || ( g.val.size() != n ) )
  return( false );
 std::vector< char > hit( n , 0 );
 for( std::size_t v = 0 ; v < n ; ++v ) {
  const int w = g.var[ v ];
  if( ( w < 0 ) || ( std::size_t( w ) >= n ) || hit[ std::size_t( w ) ] ||
      ( t.range[ std::size_t( w ) ] != t.range[ v ] ) ||
      ( g.val[ v ].size() != std::size_t( t.range[ v ] ) ) )
   return( false );
  hit[ std::size_t( w ) ] = 1;
  std::vector< char > hd( g.val[ v ].size() , 0 );
  for( const int d : g.val[ v ] ) {
   if( ( d < 0 ) || ( std::size_t( d ) >= hd.size() ) ||
       hd[ std::size_t( d ) ] )
    return( false );
   hd[ std::size_t( d ) ] = 1;
   }
  }
 const auto fact = [ & ]( int v , int d ) {
  return( SASTask::Fact{ g.var[ std::size_t( v ) ] ,
                         g.val[ std::size_t( v ) ][ std::size_t( d ) ] } );
  };
 const auto less = []( const SASTask::Fact & a , const SASTask::Fact & b ) {
  return( ( a.var < b.var ) || ( ( a.var == b.var ) && ( a.val < b.val ) ) );
  };

 // the goal onto itself
 std::vector< SASTask::Fact > goal = t.goal , mapped;
 for( const auto & f : t.goal )
  mapped.push_back( fact( f.var , f.val ) );
 std::sort( goal.begin() , goal.end() , less );
 std::sort( mapped.begin() , mapped.end() , less );
 for( std::size_t k = 0 ; k < goal.size() ; ++k )
  if( ( goal[ k ].var != mapped[ k ].var ) ||
      ( goal[ k ].val != mapped[ k ].val ) )
   return( false );

 // the operators onto operators, as multisets of their signatures: the
 // cost, the sorted prevail conditions and the sorted effects
 const auto signature = [ & ]( const SASTask::Operator & op , bool map ) {
  std::vector< std::array< int , 3 > > pre , eff;
  for( const auto & f : op.prevail ) {
   const auto m = map ? fact( f.var , f.val ) : f;
   pre.push_back( { m.var , m.val , 0 } );
   }
  for( const auto & e : op.effects ) {
   const auto v = std::size_t( e.var );
   if( map )
    eff.push_back( { g.var[ v ] ,
                     e.pre < 0 ? -1 : g.val[ v ][ std::size_t( e.pre ) ] ,
                     g.val[ v ][ std::size_t( e.post ) ] } );
   else
    eff.push_back( { e.var , e.pre , e.post } );
   }
  std::sort( pre.begin() , pre.end() );
  std::sort( eff.begin() , eff.end() );
  std::vector< int > s{ op.cost , int( pre.size() ) };
  for( const auto & a : pre )
   s.insert( s.end() , { a[ 0 ] , a[ 1 ] } );
  for( const auto & a : eff )
   s.insert( s.end() , a.begin() , a.end() );
  return( s );
  };
 std::vector< std::vector< int > > ops , images;
 for( const auto & op : t.ops ) {
  ops.push_back( signature( op , false ) );
  images.push_back( signature( op , true ) );
  }
 std::sort( ops.begin() , ops.end() );
 std::sort( images.begin() , images.end() );
 return( ops == images );
 }

}  // end( namespace )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

bool PlanningBase::is_symmetry( const PlanningSymmetry & g ) const
{
 return( structural_symmetry( *p_task , g ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

std::vector< ObjectBlock > PBeFS_di_unipi_it::find_object_blocks(
                                                        const SASTask & t )
{
 const std::size_t n = t.num_vars();
 if( t.values.size() != n )
  return( std::vector< ObjectBlock >{} );

 // the arguments of the atom of each value, by the place of the value
 // among all, the place of each name, and the objects in the order met
 std::vector< std::size_t > first( 1 , 0 );
 for( std::size_t v = 0 ; v < n ; ++v )
  first.push_back( first.back() + t.values[ v ].size() );
 std::vector< std::vector< std::string > > args( first.back() );
 std::map< std::string , std::pair< std::size_t , int > > where;
 std::vector< std::string > objects;
 std::map< std::string , std::vector< std::string > > profile;
 for( std::size_t v = 0 ; v < n ; ++v )
  for( std::size_t d = 0 ; d < t.values[ v ].size() ; ++d ) {
   const std::string & s = t.values[ v ][ d ];
   where.emplace( s , std::pair{ v , int( d ) } );
   const auto p = s.find( '(' ) , q = s.rfind( ')' );
   if( ( s.rfind( "Atom " , 0 ) != 0 ) && ( s.rfind( "NegatedAtom " , 0 ) !=
                                            0 ) )
    continue;
   if( ( p == std::string::npos ) || ( q == std::string::npos ) || ( q < p ) )
    continue;
   const std::string pred = s.substr( s.find( ' ' ) + 1 ,
                                      p - s.find( ' ' ) - 1 );
   std::size_t i = p + 1 , k = 0;
   while( i < q ) {
    auto e = s.find( ',' , i );
    if( ( e == std::string::npos ) || ( e > q ) )
     e = q;
    const auto b = s.find_first_not_of( ' ' , i );
    const auto z = s.find_last_not_of( ' ' , e - 1 );
    if( ( b < e ) && ( z != std::string::npos ) && ( z >= b ) ) {
     const std::string a = s.substr( b , z - b + 1 );
     args[ first[ v ] + d ].push_back( a );
     if( ! profile.count( a ) )
      objects.push_back( a );
     profile[ a ].push_back( pred + "/" + std::to_string( k ) );
     }
    i = e + 1;
    ++k;
    }
   }
 for( auto & [ a , pr ] : profile )
  std::sort( pr.begin() , pr.end() );

 // the name s with the objects a and b exchanged
 const auto rename = [ & ]( const std::string & s , const std::string & a ,
                            const std::string & b ) {
  const auto p = s.find( '(' ) , q = s.rfind( ')' );
  if( ( p == std::string::npos ) || ( q == std::string::npos ) ||
      ( q < p ) )
   return( s );
  std::string r = s.substr( 0 , p + 1 );
  for( std::size_t i = p + 1 ; i <= q ; ) {
   auto e = s.find( ',' , i );
   if( ( e == std::string::npos ) || ( e > q ) )
    e = q;
   const auto bg = s.find_first_not_of( ' ' , i );
   std::string piece = s.substr( i , e - i );
   if( bg < e ) {
    const auto z = s.find_last_not_of( ' ' , e - 1 );
    const std::string x = s.substr( bg , z - bg + 1 );
    if( ( x == a ) || ( x == b ) )
     piece = s.substr( i , bg - i ) + ( x == a ? b : a ) +
             s.substr( z + 1 , e - z - 1 );
    }
   r += piece;
   r += s[ e ];
   i = e + 1;
   }
  return( r + s.substr( q + 1 ) );
  };

 // the exchange of a and b as a map of the facts, empty if the names
 // renamed are not those of a variable
 const auto exchange = [ & ]( const std::string & a ,
                              const std::string & b ) {
  PlanningSymmetry g;
  g.var.assign( n , -1 );
  g.val.resize( n );
  for( std::size_t v = 0 ; v < n ; ++v ) {
   const auto & names = t.values[ v ];
   long w = -1;
   for( std::size_t d = 0 ; d < names.size() ; ++d ) {
    const auto it = where.find( rename( names[ d ] , a , b ) );
    if( ( it == where.end() ) ||
        ( ( w >= 0 ) && ( it->second.first != std::size_t( w ) ) &&
          ( args[ first[ v ] + d ].size() > 0 ) ) )
     return( PlanningSymmetry{} );
    if( args[ first[ v ] + d ].size() > 0 )
     w = long( it->second.first );
    }
   if( w < 0 )
    w = long( v );
   const auto & to = t.values[ std::size_t( w ) ];
   if( to.size() != names.size() )
    return( PlanningSymmetry{} );
   g.var[ v ] = int( w );
   for( std::size_t d = 0 ; d < names.size() ; ++d ) {
    const auto it = std::find( to.begin() , to.end() ,
                               rename( names[ d ] , a , b ) );
    if( it == to.end() )
     return( PlanningSymmetry{} );
    g.val[ v ].push_back( int( it - to.begin() ) );
    }
   }
  if( ! structural_symmetry( t , g ) )
   return( PlanningSymmetry{} );
  return( g );
  };

 // the classes of the objects
 std::vector< std::vector< std::string > > classes;
 for( const auto & a : objects ) {
  bool placed = false;
  for( auto & c : classes )
   if( ( profile[ c[ 0 ] ] == profile[ a ] ) &&
       ! exchange( c[ 0 ] , a ).var.empty() ) {
    c.push_back( a );
    placed = true;
    break;
    }
  if( ! placed )
   classes.push_back( { a } );
  }

 // the block of each class, kept if it is the class and keeps a forest
 const auto mentions = [ & ]( std::size_t v , const std::string & a ) {
  for( std::size_t d = 0 ; d < t.values[ v ].size() ; ++d ) {
   const auto & x = args[ first[ v ] + d ];
   if( std::find( x.begin() , x.end() , a ) != x.end() )
    return( true );
   }
  return( false );
  };
 std::vector< ObjectBlock > kept;
 for( const auto & c : classes ) {
  if( c.size() < 2 )
   continue;
  std::vector< PlanningSymmetry > g( c.size() );
  for( std::size_t i = 1 ; i < c.size() ; ++i )
   g[ i ] = exchange( c[ 0 ] , c[ i ] );
  ObjectBlock x;
  std::vector< int > row;
  bool ok = true;
  for( std::size_t v = 0 ; v < n ; ++v ) {
   if( std::size_t( g[ 1 ].var[ v ] ) != v ) {
    if( mentions( v , c[ 0 ] ) )
     row.push_back( int( v ) );
    continue;
    }
   std::vector< int > moved;
   for( std::size_t d = 0 ; d < g[ 1 ].val[ v ].size() ; ++d )
    if( ( g[ 1 ].val[ v ][ d ] != int( d ) ) &&
        ( std::find( args[ first[ v ] + d ].begin() ,
                     args[ first[ v ] + d ].end() , c[ 0 ] ) !=
          args[ first[ v ] + d ].end() ) )
     moved.push_back( int( d ) );
   if( moved.empty() )
    continue;
   if( moved.size() > 1 ) {
    ok = false;
    break;
    }
   ObjectBlock::Ref r{ int( v ) , { moved[ 0 ] } };
   for( std::size_t i = 1 ; i < c.size() ; ++i )
    r.val.push_back( g[ i ].val[ v ][ std::size_t( moved[ 0 ] ) ] );
   x.refs.push_back( std::move( r ) );
   }
  if( ! ok || ( row.empty() && x.refs.empty() ) )
   continue;
  if( ! row.empty() ) {
   x.rows.push_back( row );
   for( std::size_t i = 1 ; i < c.size() ; ++i ) {
    x.rows.emplace_back();
    for( const int v : row )
     x.rows.back().push_back( g[ i ].var[ std::size_t( v ) ] );
    }
   }
  try {
   const ObjectBlocks one( t.range , { x } );
   std::vector< std::vector< int > > perm( 1 );
   for( std::size_t i = 1 ; ok && ( i < c.size() ) ; ++i ) {
    perm[ 0 ].resize( c.size() );
    std::iota( perm[ 0 ].begin() , perm[ 0 ].end() , 0 );
    std::swap( perm[ 0 ][ 0 ] , perm[ 0 ][ i ] );
    PlanningSymmetry p;
    one.permutation( perm , p.var , p.val );
    ok = ( p.var == g[ i ].var ) && ( p.val == g[ i ].val );
    }
   if( ! ok )
    continue;
   auto all = kept;
   all.push_back( x );
   const ObjectBlocks forest( t.range , all );
   kept.push_back( std::move( x ) );
   }
  catch( const std::invalid_argument & ) {}
  }
 return( kept );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

bool PlanningBase::consistent_heuristic( void ) const noexcept
{
 return( ( p_sym == nullptr ) ||
         ( f_heuristic == PlanningHeuristic::blind ) ||
         ( f_heuristic == PlanningHeuristic::hmax ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void PlanningBase::canonical( std::vector< int > & x ,
                              PlanningSymmetry * p ) const
{
 if( ! p_sym )
  return;
 thread_local std::vector< int > y;
 if( p_blocks ) {
  // x <- B( x ), then B( g( x ) ) while smaller
  thread_local std::vector< std::vector< int > > perm;
  PlanningSymmetry s;
  p_blocks->canonical( x , p ? & perm : nullptr );
  if( p ) {
   p_blocks->permutation( perm , s.var , s.val );
   *p = compose( s , *p );
   }
  for( bool smaller = true ; smaller ; ) {
   smaller = false;
   for( const PlanningSymmetry & g : *p_sym ) {
    y.resize( x.size() );
    for( std::size_t v = 0 ; v < x.size() ; ++v )
     y[ std::size_t( g.var[ v ] ) ] = g.val[ v ][ std::size_t( x[ v ] ) ];
    p_blocks->canonical( y , p ? & perm : nullptr );
    if( y < x ) {
     x.swap( y );
     if( p ) {
      p_blocks->permutation( perm , s.var , s.val );
      *p = compose( s , compose( g , *p ) );
      }
     smaller = true;
     }
    }
   }
  return;
  }
 for( bool smaller = true ; smaller ; ) {
  smaller = false;
  for( const PlanningSymmetry & g : *p_sym ) {
   y.resize( x.size() );
   for( std::size_t v = 0 ; v < x.size() ; ++v )
    y[ std::size_t( g.var[ v ] ) ] = g.val[ v ][ std::size_t( x[ v ] ) ];
   if( y < x ) {
    x.swap( y );
    if( p )
     *p = compose( g , *p );
    smaller = true;
    }
   }
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void PlanningBase::build_nblocks( void ) const
{
 const SASTask & t = *p_task;
 const std::size_t n = t.num_vars();
 NBlocks & x = *p_nb;
 std::vector< std::vector< Fact > > pre( t.ops.size() );
 for( std::size_t a = 0 ; a < t.ops.size() ; ++a )
  pre[ a ] = t.preconditions( a );
 const double facts = double( p_strips->num_facts );
 std::vector< int > vars;
 std::vector< std::size_t > mult;
 std::size_t size = 1 , held = 0;
 for( ; ; ) {
  int best = -1;
  std::size_t best_deg = 0 , best_size = 0;
  for( std::size_t v = 0 ; v < n ; ++v ) {
   if( std::find( vars.begin() , vars.end() , int( v ) ) != vars.end() )
    continue;
   const auto r = std::size_t( t.range[ v ] );
   const auto sz = size * r;
   if( ( r < 2 ) || ( sz > x.max_nblocks ) || ( ( x.max_facts > 0 ) &&
       ( double( held + r ) > x.max_facts * facts ) ) )
    continue;
   auto vs = vars;
   auto ms = mult;
   vs.push_back( int( v ) );
   ms.push_back( size );
   std::size_t deg = 0;
   ( void ) abstract_graph( t , pre , vs , ms , sz , & deg );
   if( ( best < 0 ) || ( deg < best_deg ) ||
       ( ( deg == best_deg ) && ( sz > best_size ) ) ) {
    best = int( v );
    best_deg = deg;
    best_size = sz;
    }
   }
  if( best < 0 )
   break;
  vars.push_back( best );
  mult.push_back( size );
  held += std::size_t( t.range[ std::size_t( best ) ] );
  size = best_size;
  }
 const auto g = abstract_graph( t , pre , vars , mult , size , nullptr );
 x.vars = std::move( vars );
 x.mult = std::move( mult );
 x.first.assign( 1 , 0 );
 for( const auto & s : g ) {
  x.succ.insert( x.succ.end() , s.begin() , s.end() );
  x.first.push_back( x.succ.size() );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

int PlanningBase::evaluate( const std::vector< int > & s ) const
{
 switch( f_heuristic ) {
  case( PlanningHeuristic::blind ):
   return( 0 );
  case( PlanningHeuristic::goal_count ): {
   int h = 0;
   for( const auto & g : p_task->goal )
    h += s[ std::size_t( g.var ) ] != g.val;
   return( h );
   }
  case( PlanningHeuristic::lmcut ):
   return( ( *p_lmcut )( s ) );
  case( PlanningHeuristic::pdb ):
   return( ( *p_pdb )( s ) );
  case( PlanningHeuristic::mas ):
   return( ( *p_mas )( s ) );
  case( PlanningHeuristic::cegar ):
   return( ( *p_cegar )( s ) );
  case( PlanningHeuristic::cegar_add ):
   return( ( *p_cegar_add )( s ) );
  case( PlanningHeuristic::external ):
   return( f_external( s ) );
  default:
   return( ( *p_relaxed )( s ) );
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File Planning.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
