/*--------------------------------------------------------------------------*/
/*----------------------------- File incbnb.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the incremental
 * Branch-and-Bound (B&B) [see IncrementalBranchAndBound.h]: sequences of
 * batches of random changes of a knapsack (capacities lowered and raised,
 * profits changed), of a maximum clique (edges removed) and of a flowshop
 * (times changed), after each of which the re-solve of the kept tree, by
 * the rule of each event on each leaf and by the rule of the whole batch,
 * has to give the value of a search from the root of the new problem, and
 * of the dynamic program for the knapsack; the coalescing of a batch; and
 * the same sequences by the parallel schemes on the three runtimes.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Università di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>

#include <cstdint>

#include <optional>

#include <random>

#include <string>

#include <type_traits>

#include <vector>

#include "PBeFS/bnb/Flowshop.h"

#include "PBeFS/bnb/IncrementalBranchAndBound.h"

#include "PBeFS/bnb/Knapsack.h"

#include "PBeFS/bnb/MaxClique.h"

#include "test.h"

#ifdef PBEFS_HAS_OPENMP
 #include "ADS/parallel/OpenMPExecutor.h"
#endif

#ifdef PBEFS_HAS_FASTFLOW
 #include "ADS/parallel/FastFlowExecutor.h"
#endif

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

using namespace PBeFS_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/*--------------------------------------------------------------------------*/
// the name of a scheme and of a repair

std::string scheme_tag( BBScheme s , unsigned p , BBRepair r )
{
 return( std::string( bb_scheme_name( s ) ) + " p=" + std::to_string( p ) +
         ( r == BBRepair::per_leaf ? " per leaf" : " per batch" ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the name of a selection
std::string selection_tag( Selection s )
{
 switch( s ) {
  case( Selection::depth_first ):
   return( "depth-first" );
  case( Selection::plunging ):
   return( "plunging" );
  default:
   return( "best-first" );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// a sequence of batches of random changes of the problem q: after the
// first search and after each batch, the incremental searches by each
// repair (with and without the restart) give the value of a search from
// the root (and ref( q ), if it is given, e.g., the dynamic program), with
// the bound equal to the value (with a tolerance, a value and a bound
// within it of ref( q )); the new value of the incumbent node after a
// batch is told if the problem gives it [see Flowshop::revalue()];
// extra( b , tell ) may tell more events after the batch b; with an empty
// batch every leaf stays closed

template< class Executor , class Q , class Ref , class Extra >
void check_sequence( Q & q , const BasicParallelBBOptions< bb_value_t< Q > >
                     & o , BBScheme s , std::size_t batches ,
                     std::size_t per , std::uint64_t seed ,
                     const std::string & name , Ref && ref , Extra && extra )
{
 using V = bb_value_t< Q >;
 using Inc = IncrementalBranchAndBound< Q , Executor >;
 std::vector< BBRepair > repairs = { BBRepair::per_leaf , BBRepair::per_leaf ,
                                     BBRepair::per_batch };
 std::vector< Inc > inc;
 for( const BBRepair r : repairs )
  inc.emplace_back( q , o , s , r );
 inc[ 1 ].set_restart( 0 );           // the repair, never the root
 std::vector< std::optional< typename Q::node_type > > node( inc.size() );
 std::mt19937_64 gen( seed );
 const bool exact = ( o.abs_gap == 0 ) && ( o.rel_gap == 0 );
 bool ok = true;
 std::string bad;

 for( std::size_t b = 0 ; b <= batches ; ++b ) {
  if( b > 0 ) {
   const auto ev = q.random_changes( gen , per );
   for( auto & x : inc )
    for( const auto & e : ev )
     x.on( e );
   for( std::size_t i = 0 ; i < inc.size() ; ++i ) {
    if constexpr( requires { q.revalue( *node[ i ] ); } )
     if( node[ i ] )
      if( const std::optional< V > v = q.revalue( *node[ i ] ) )
       inc[ i ].on( BBIncumbentRevalued< V >{ *v } );
    extra( b , [ & ]( const auto & e ) { inc[ i ].on( e ); } );
    }
   }
  BasicBBOptions< V > so = o;
  const auto root = branch_and_bound( q , so );
  const std::optional< V > r = ref( q );
  for( std::size_t i = 0 ; i < inc.size() ; ++i ) {
   const auto sol = inc[ i ].solve();
   node[ i ] = sol.node;
   bool good = ( sol.status == root.status ) &&
               ( ( ! root.feasible() ) || sol.node );
   if( exact )
    good = good && ( ( ! root.feasible() ) ||
                     ( ( sol.value == root.value ) &&
                       ( sol.bound == sol.value ) ) ) &&
           ( ( ! r ) || ( sol.value == *r ) );
   else                       // within the tolerance of the optimum *r
    good = good && r && ( std::abs( sol.value - *r ) <= o.abs_gap ) &&
           ( Q::sense == Sense::minimize ? sol.bound <= *r
                                         : sol.bound >= *r );
   // the leaves kept, none of which can beat an optimal incumbent but
   // those that the dominance discarded
   const auto & leaves = inc[ i ].leaves();
   good = good && ( leaves.size() == inc[ i ].size() );
   if( exact && sol.feasible() && ! o.dominance )
    for( const auto & l : leaves )
     if( BBValueTraits< V >::finite( l.bound ) &&
         ( l.bound < detail::bb_signed< Q >( sol.value ) ) )
      good = false;
   // the solution of the incumbent, where the problem gives it, of its value
   if constexpr( requires { q.solution( *sol.node ); q.p; q.w; q.cap; } )
    if( sol.node ) {
     const auto x = q.solution( *sol.node );
     long pv = 0 , wv = 0;
     for( std::size_t j = 0 ; j < x.size() ; ++j )
      if( x[ j ] ) {
       pv += q.p[ j ];
       wv += q.w[ j ];
       }
     good = good && ( wv <= q.cap ) && ( V( pv ) == sol.value );
     }
   if( ! good ) {
    ok = false;
    bad += " batch " + std::to_string( b ) + " " +
           scheme_tag( s , o.threads , repairs[ i ] ) +
           ( i == 1 ? " no restart" : "" );
    }
   }
  }

 // a batch with no event closes every leaf, but those that the dominance
 // discarded with a bound that beats the incumbent
 bool still = true;
 for( auto & x : inc ) {
  const auto sol = x.solve();
  still = still && ( o.dominance || ( ( sol.stats.evaluated == 0 ) &&
                                      ( x.repair_stats().seeds == 0 ) ) );
  }
 check( ok && still , name + ", " + std::to_string( batches ) +
        " batches of " + std::to_string( per ) + ", " +
        std::string( bb_scheme_name( s ) ) + " p=" +
        std::to_string( o.threads ) + bad );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the sequences of the three problems by the scheme s with p workers

template< class Executor >
void check_problems( BBScheme s , unsigned p , Selection sel ,
                     std::uint64_t seed )
{
 const auto nothing = []( std::size_t , auto && ) {};
 const std::string tag = " (" + selection_tag( sel ) + ")";
 const auto dp = []( const auto & k ) {
  return( std::optional< bb_value_t< std::decay_t< decltype( k ) > > >(
           k.optimum() ) );
  };
 const auto unknown = []( const auto & ) {
  return( std::optional< int >() );
  };

 // the knapsack, with explicit children for the larger capacities, with a
 // tolerance, and a batch that forgets the bounds of the first levels and
 // the incumbent; the integer values too
 {
  ParallelBBOptions o;
  o.threads = p;
  o.selection = sel;
  Knapsack kp = Knapsack::random( 1 , 35 , 100 , seed );
  kp.explicit_children = true;
  check_sequence< Executor >( kp , o , s , 6 , 2 , seed , "knapsack" + tag ,
                              dp , nothing );
  ParallelBBOptions t = o;
  t.abs_gap = 3;
  check_sequence< Executor >( kp , t , s , 3 , 2 , seed ,
                              "knapsack, tolerance 3" + tag , dp , nothing );
  ParallelBBOptions od = o;            // the dominated leaves repaired
  od.dominance = true;
  check_sequence< Executor >( kp , od , s , 6 , 2 , seed ,
                              "knapsack, dominance" + tag , dp , nothing );
  Knapsack kr = Knapsack::random( 2 , 30 , 100 , seed + 1 );
  check_sequence< Executor >( kr , o , s , 4 , 3 , seed ,
                              "knapsack, restrictions" + tag , dp ,
                              [ & ]( std::size_t b , auto && tell ) {
                               using N = Knapsack::node_type;
                               if( b % 2 == 0 )
                                return;
                               tell( BBBoundsInvalidated< N >{
                                      []( const N & n ) {
                                       return( n.k < 4 ); } } );
                               tell( BBIncumbentInvalidated{} );
                               } );
  BasicParallelBBOptions< long > ol;
  ol.threads = p;
  ol.selection = sel;
  BasicKnapsack< long > kl = BasicKnapsack< long >::random( 0 , 30 , 80 ,
                                                            seed + 2 );
  kl.explicit_children = true;
  check_sequence< Executor >( kl , ol , s , 5 , 2 , seed ,
                              "knapsack, integer values" + tag , dp ,
                              nothing );
  }

 // the clique, its edges removed, the incumbent revalued if still a clique
 {
  BasicParallelBBOptions< int > o;
  o.threads = p;
  o.selection = sel;
  MaxClique mc( BitGraph::random( 60 , 50 , seed ) );
  mc.strict_children = true;
  check_sequence< Executor >( mc , o , s , 6 , 150 , seed , "clique" + tag ,
                              unknown , nothing );
  }

 // the flowshop, its times changed, the incumbent revalued
 {
  BasicParallelBBOptions< int > o;
  o.threads = p;
  o.selection = sel;
  Flowshop f = Flowshop::random( 7 , 4 , seed );
  check_sequence< Executor >( f , o , s , 5 , 2 , seed , "flowshop" + tag ,
                              unknown , nothing );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the coalescing of a batch and the rules of the events on a leaf of the
// knapsack (a maximization: the bounds of the leaves negated)

void check_batch( void )
{
 using N = Knapsack::node_type;
 using Leaf = BBLeaf< N >;
 const Knapsack kp = Knapsack::random( 1 , 10 , 50 , 3 );
 const auto add = []( double c ) {
  return( [ c ]( const N & ) { return( std::optional< double >( c ) ); } );
  };

 // the enlarged bound with the bound U2: one free item of weight and
 // profit 10 in the capacity 9 has U2 = 0, and 10 with the capacity 10
 {
  Knapsack one;
  one.p = { 10 };
  one.w = { 10 };
  one.cap = 9;
  one.explicit_children = true;
  one.martello_toth = true;
  N r = one.root();
  const double u2 = one.evaluate( r ).bound;
  const auto ev = one.set_capacity( 10 );
  const auto * en = ev.empty() ? nullptr :
                    std::get_if< BBRegionEnlarged< N > >( & ev.front() );
  const std::optional< double > b = ( en && en->bound ) ?
                                    en->bound( r , u2 ) : std::nullopt;
  check( ( u2 == 0 ) && ( ( ! b ) || ( *b >= 10 ) ) , "the enlarged "
         "capacity with U2 gives a bound not below the new optimum" );
  }

 const unsigned all = BBObjectiveChanged< N >::effects;

 BBBatch< Knapsack > b;
 b.set_incumbent( -7 , kp.root() );
 b.told( BBObjectiveChanged< N >{ nullptr , nullptr , all , 1 } );
 b.told( BBObjectiveChanged< N >{ nullptr , nullptr , all , 2 } );
 Leaf l{ kp.root() , -10 , 0 , BBLeafKind::pruned , -7 };
 const auto f = b.apply( l );
 check( ( b.events().size() == 1 ) && ( b.told_count() == 2 ) &&
        ( l.bound == -13 ) && f.corrected && f.dropped &&
        ! BBValueTraits< double >::finite( l.value ) &&
        ! BBValueTraits< double >::finite( b.incumbent() ) ,
        "two changes of the whole objective become one, the shifts "
        "summed" );

 b.clear();
 b.told( BBObjectiveChanged< N >{ nullptr , add( 1 ) } );
 b.told( BBObjectiveChanged< N >{ nullptr , add( 2 ) } );
 Leaf l2{ kp.root() , -10 , 0 , BBLeafKind::pruned , -7 };
 const auto f2 = b.apply( l2 );
 check( ( b.events().size() == 2 ) && ( l2.bound == -13 ) && f2.corrected ,
        "two changes of the whole objective with a correction of each node "
        "kept apart, both applied" );

 // a shift with a correction, then a change with neither: one event, and
 // the bound lost, since the second change has no bound
 b.clear();
 b.told( BBObjectiveChanged< N >{ nullptr , add( 5 ) , all , 1 } );
 b.told( BBObjectiveChanged< N >{ nullptr , add( 5 ) , all , 2 } );
 b.told( BBObjectiveChanged< N >{} );
 Leaf l3{ kp.root() , -10 , 0 , BBLeafKind::pruned , -7 };
 const auto f3 = b.apply( l3 );
 check( ( b.events().size() == 1 ) && f3.lost && ! f3.corrected &&
        ( l3.bound == - BBValueTraits< double >::infinity() ) ,
        "a change of the whole objective with no bound merged into the "
        "shifts before it, the bound lost" );

 // the other way round: neither, then a shift with a correction
 b.clear();
 b.told( BBObjectiveChanged< N >{} );
 b.told( BBObjectiveChanged< N >{ nullptr , add( 5 ) , all , 1 } );
 Leaf l4{ kp.root() , -10 , 0 , BBLeafKind::pruned , -7 };
 const auto f4 = b.apply( l4 );
 check( ( b.events().size() == 1 ) && f4.lost && ! f4.corrected &&
        ( l4.bound == - BBValueTraits< double >::infinity() ) ,
        "a shift merged into a change of the whole objective with no "
        "bound, the bound lost" );

 b.clear();
 b.set_incumbent( -7 , kp.root() );
 b.told( BBIncumbentRevalued<>{ 9 } );
 b.told( BBRegionRestricted< N >{ []( const N & n ) { return( n.k > 0 ); } } );
 const bool restricting = b.restricting();
 b.told( BBRegionEnlarged< N >{} );
 b.told( BBBoundsInvalidated< N >{} );
 Leaf i{ kp.root() , BBValueTraits< double >::infinity() , 0 ,
         BBLeafKind::infeasible };
 const auto g = b.apply( i );
 check( restricting && ! b.restricting() && ( b.events().size() == 2 ) &&
        ! BBValueTraits< double >::finite( b.incumbent() ) && g.reopened &&
        ( i.kind == BBLeafKind::open ) &&
        ( i.bound == - BBValueTraits< double >::infinity() ) ,
        "a forgetting of every bound drops the events before it and the "
        "incumbent, and reopens an infeasible leaf" );

 b.clear();
 b.set_incumbent( -7 , kp.root() );
 b.told( BBBoundsInvalidated< N >{ []( const N & n ) {
                                     return( n.k > 0 ); } } );
 const bool kept = b.incumbent() == -7;
 b.told( BBBoundsInvalidated< N >{ []( const N & n ) {
                                     return( n.k == 0 ); } } );
 const bool forgot = ! BBValueTraits< double >::finite( b.incumbent() );
 b.told( BBIncumbentRevalued<>{ 7 } );
 check( kept && forgot && ( b.incumbent() == -7 ) ,
        "a forgetting drops the incumbent only if it affects its node, and "
        "BBIncumbentRevalued sets it again" );

 b.clear();
 b.told( BBRegionRestricted< N >{} );
 Leaf j{ kp.root() , -10 , 0 , BBLeafKind::infeasible };
 Leaf k{ kp.root() , -10 , 0 , BBLeafKind::feasible , -8 };
 b.apply( j );
 const auto h = b.apply( k );
 check( ( j.kind == BBLeafKind::infeasible ) && ( k.bound == -10 ) &&
        h.dropped && ! h.lost && ! BBValueTraits< double >::finite(
                                                        b.incumbent() ) ,
        "a restriction keeps the bounds and the infeasible leaves, and "
        "drops the values and the incumbent of the nodes it concerns" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the complete graph of 6 vertices, all its edges but one removed after the
// first search: the clique of the two ends of the edge left, which with
// strict children is a leaf of the kept tree, and otherwise the clique of
// a branched node, lost

void check_clique_cover( void )
{
 const std::size_t n = 6;
 BitGraph h( n );
 for( std::size_t i = 0 ; i < n ; ++i )
  for( std::size_t j = i + 1 ; j < n ; ++j )
   h.add_edge( i , j );
 bool ok = true;
 for( std::size_t a = 0 ; a < n ; ++a )
  for( std::size_t b = a + 1 ; b < n ; ++b ) {
   MaxClique q( h );
   q.strict_children = true;
   IncrementalBranchAndBound< MaxClique > inc( q );
   inc.set_restart( 0 );
   ok = ok && ( inc.solve().value == int( n ) );
   for( std::size_t i = 0 ; i < n ; ++i )
    for( std::size_t j = i + 1 ; j < n ; ++j )
     if( ( i != a ) || ( j != b ) )
      for( auto & e : q.remove_edge( i , j ) )
       inc.on( e );
   ok = ok && ( inc.solve().value == 2 );
   }
 check( ok , "the clique of the only edge left of a complete graph, with "
        "strict children" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// an incremental B&B attached to the subject of the problem q, of the
// policy ADS::Dynamic<>, against one told the events that the setters
// return: the same values, bounds, evaluations and leaves after each batch,
// the batches of ADS of the odd rounds coalesced; the class of the events

template< class Q , class Change >
void check_observed( Q & q , const BasicParallelBBOptions< bb_value_t< Q > >
                     & o , std::size_t rounds , std::uint64_t seed ,
                     const std::string & name , Change && change )
{
 using Inc = IncrementalBranchAndBound< Q , ADS::ThreadPool >;
 Inc told( q , o ) , seen( q , o );
 q.subject().attach( seen );
 std::mt19937_64 gen( seed );
 bool same = true;
 for( std::size_t r = 0 ; r <= rounds ; ++r ) {
  if( r > 0 ) {
   std::vector< typename Q::Modification > ev;
   if( r % 2 ) {
    auto b = ADS::batch( q );
    ev = change( gen );
    }
   else
    ev = change( gen );
   for( const auto & e : ev )
    told.on( e );
   }
  const auto x = told.solve();
  const auto y = seen.solve();
  same = same && ( x.value == y.value ) && ( x.bound == y.bound ) &&
         ( x.stats.evaluated == y.stats.evaluated ) &&
         ( told.size() == seen.size() );
  }
 check( same , name + ": an incremental B&B attached to the subject of the "
        "problem, " + std::to_string( rounds ) + " batches" );
 seen.on( ADS::mod::Rebuilt{} );               // from the root
 const auto x = told.solve();
 const auto y = seen.solve();
 told.restart();
 const auto z = told.solve();
 check( ( x.value == y.value ) && ( x.bound == y.bound ) &&
        ( y.value == z.value ) && ( seen.size() == told.size() ) &&
        ( y.stats.evaluated == z.stats.evaluated ) && ( z.stats.evaluated >
                                                        x.stats.evaluated ) ,
        name + ": a Rebuilt, as restart()" );
 }

// an event that only grows the region

struct Grows {
 static constexpr unsigned effects = ADS::mod::effect::grows;
 static constexpr ADS::mod::Role role = ADS::mod::Role::Insert;
 };

static void check_subjects( void )
{
 using N = Knapsack::node_type;
 static_assert( ( ( search_effects_v< BBRegionRestricted< N > > &
                    SearchEffect::bounds_kept ) != 0u ) &&
                ( ( search_effects_v< BBRegionEnlarged< N > > &
                    SearchEffect::bounds_may_drop ) != 0u ) &&
                ( search_effects_v< BBBoundsInvalidated< N > > ==
                  ( SearchEffect::bounds_may_drop |
                    SearchEffect::incumbent_dropped |
                    SearchEffect::forget ) ) &&
                ( ( search_effects_v< BBNodesUpdated< N > > &
                    SearchEffect::data_only ) != 0u ) &&
                ( search_effects_v< EdgeCostRaised< int , int > > ==
                  ( SearchEffect::bounds_kept |
                    SearchEffect::incumbent_dropped ) ) &&
                ( search_effects_v< EdgeCostLowered< int , int > > ==
                  SearchEffect::bounds_may_drop ) ,
                "the class of the events for a search" );
 static_assert( ( search_effects_v< Grows > ==
                  SearchEffect::bounds_may_drop ) &&
                ( search_effects_v< EdgeCostRaised< int , int > ,
                                    Sense::maximize > ==
                  SearchEffect::bounds_may_drop ) &&
                ( search_effects_v< EdgeCostLowered< int , int > ,
                                    Sense::maximize > ==
                  ( SearchEffect::bounds_kept |
                    SearchEffect::incumbent_dropped ) ) &&
                ( ( search_effects_v< ADS::mod::Rebuilt > &
                    SearchEffect::forget ) != 0u ) ,
                "the class of the events by their four effects and the "
                "sense" );
 const BBObjectiveChanged< N > rise{ nullptr , nullptr ,
                                     ADS::mod::effect::up } , any{};
 check( ( search_effects_of( rise ) == ( SearchEffect::bounds_kept |
                                         SearchEffect::incumbent_dropped ) )
        && ( search_effects_of( rise , Sense::maximize ) ==
             SearchEffect::bounds_may_drop ) &&
        ( search_effects_of( any ) == ( SearchEffect::bounds_may_drop |
                                        SearchEffect::incumbent_dropped ) ) ,
        "the class of a change of the objective by its direction" );
 static_assert( std::is_empty_v< ADS::mod::SubjectMember< ADS::NoObservers ,
                Knapsack::modifications > > , "no subject, no cost" );
 ParallelBBOptions o;
 o.threads = 1;
 BasicKnapsack< double , ADS::Dynamic<> > kp =
  BasicKnapsack< double , ADS::Dynamic<> >::random( 1 , 30 , 100 , 5 );
 kp.explicit_children = true;
 check_observed( kp , o , 6 , 5 , "knapsack" , [ & ]( auto & g ) {
  return( kp.random_changes( g , 2 ) );
  } );
 BasicParallelBBOptions< int > oi;
 oi.threads = 1;
 BasicMaxClique< ADS::Dynamic<> > mc( BitGraph::random( 50 , 50 , 6 ) );
 mc.strict_children = true;
 check_observed( mc , oi , 5 , 6 , "clique" , [ & ]( auto & g ) {
  return( mc.random_changes( g , 80 ) );
  } );
 BasicFlowshop< ADS::Dynamic<> > f = BasicFlowshop< ADS::Dynamic<> >::random(
                                      7 , 4 , 7 );
 check_observed( f , oi , 5 , 7 , "flowshop" , [ & ]( auto & g ) {
  return( f.random_changes( g , 2 ) );
  } );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*------------------------- THE CASES OF THE TESTER ------------------------*/
/*--------------------------------------------------------------------------*/
// the sequential incremental B&B, by the selections best-first,
// depth-first and plunging

void test_bb_incremental( const std::string & )
{
 check_batch();
 check_clique_cover();
 check_subjects();
 std::uint64_t seed = 11;
 for( const Selection sel : { Selection::best_first , Selection::depth_first ,
                              Selection::plunging } )
  check_problems< ADS::ThreadPool >( BBScheme::sequential , 1 , sel ,
                                     seed++ );

 // the capacity raised over the weight of a node pruned before its
 // evaluation, whose bound is that of an ancestor, below the profit of the
 // node: at the batch 13 the search ended below the optimum
 const auto dp = []( const Knapsack & k ) {
  return( std::optional< double >( double( k.optimum() ) ) );
  };
 const auto nothing = []( std::size_t , auto && ) {};
 for( const BBScheme s : { BBScheme::sequential ,
                           BBScheme::deterministic } ) {
  Knapsack kp = Knapsack::random( 2 , 30 , 1000 , 203 );
  kp.explicit_children = true;
  ParallelBBOptions o;
  o.threads = 1;
  check_sequence< ADS::ThreadPool >( kp , o , s , 13 , 2 , 8 ,
                                     "knapsack, capacities raised over "
                                     "nodes that did not fit" , dp ,
                                     nothing );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the incremental B&B by the parallel schemes on the runtime Executor

template< class Executor >
void test_bb_incremental_parallel( const std::string & )
{
 std::uint64_t seed = 21;
 for( const unsigned p : case_workers( { 2 , 4 } , { 2 } ) )
  for( const BBScheme s : { BBScheme::distributed , BBScheme::stealing ,
                            BBScheme::shared , BBScheme::deterministic } )
   check_problems< Executor >( s , p , Selection::best_first , seed++ );
 }

void test_bb_incremental_thread( const std::string & d ) {
 test_bb_incremental_parallel< ADS::ThreadPool >( d ); }

#ifdef PBEFS_HAS_OPENMP
void test_bb_incremental_openmp( const std::string & d ) {
 test_bb_incremental_parallel< ADS::OpenMPExecutor >( d ); }
#endif

#ifdef PBEFS_HAS_FASTFLOW
void test_bb_incremental_fastflow( const std::string & d ) {
 test_bb_incremental_parallel< ADS::FastFlowExecutor >( d ); }
#endif

/*--------------------------------------------------------------------------*/
/*-------------------------- End File incbnb.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
