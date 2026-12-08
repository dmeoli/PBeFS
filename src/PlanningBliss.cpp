/*--------------------------------------------------------------------------*/
/*------------------------- File PlanningBliss.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * find_symmetries() of a PBeFS built with bliss: the generators of the
 * automorphisms of the problem description graph of the task, as
 * Shleyfman et al. (AAAI 2015) define it.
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

#include <cstddef>

#include <map>

#include <vector>

#include "graph.hh"

#include "PBeFS/astar/Planning.h"

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

using namespace PBeFS_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*---------------------------- find_symmetries -----------------------------*/
/*--------------------------------------------------------------------------*/

std::vector< PlanningSymmetry > PBeFS_di_unipi_it::find_symmetries(
                                                       const SASTask & t )
{
 // the colors: the variables, the facts, the facts of the goal, the
 // preconditions, the effects, then one per cost of the operators
 enum : unsigned int { var_c = 0 , fact_c , goal_c , pre_c , eff_c , op_c };

 const std::size_t n = t.num_vars();
 std::vector< unsigned int > first( n );
 bliss::Graph g;
 for( std::size_t v = 0 ; v < n ; ++v )
  g.add_vertex( var_c );
 for( std::size_t v = 0 ; v < n ; ++v ) {
  first[ v ] = g.get_nof_vertices();
  for( int d = 0 ; d < t.range[ v ] ; ++d )
   g.add_edge( unsigned( v ) , g.add_vertex( fact_c ) );
  }
 const auto fact = [ & ]( int v , int d ) {
  return( first[ std::size_t( v ) ] + unsigned( d ) );
  };
 for( const SASTask::Fact & f : t.goal )
  g.change_color( fact( f.var , f.val ) , goal_c );

 // an operator is a vertex of the color of its cost, joined to its
 // preconditions and to its effects through a vertex of their kind
 std::map< int , unsigned int > cost_c;
 for( const SASTask::Operator & op : t.ops )
  cost_c.emplace( op.cost , 0 );
 unsigned int c = op_c;
 for( auto & [ cost , col ] : cost_c )
  col = c++;
 for( std::size_t o = 0 ; o < t.ops.size() ; ++o ) {
  const unsigned int ov = g.add_vertex( cost_c[ t.ops[ o ].cost ] );
  for( const SASTask::Fact & f : t.preconditions( o ) ) {
   const unsigned int p = g.add_vertex( pre_c );
   g.add_edge( ov , p );
   g.add_edge( p , fact( f.var , f.val ) );
   }
  for( const SASTask::Effect & e : t.ops[ o ].effects ) {
   const unsigned int q = g.add_vertex( eff_c );
   g.add_edge( ov , q );
   g.add_edge( q , fact( e.var , e.post ) );
   }
  }

 // each generator, read on the variables and on their facts
 std::vector< PlanningSymmetry > gens;
 bliss::Stats stats;
 g.find_automorphisms( stats , [ & ]( unsigned int , const unsigned int * a ) {
  PlanningSymmetry s;
  s.var.resize( n );
  s.val.resize( n );
  for( std::size_t v = 0 ; v < n ; ++v ) {
   const std::size_t w = a[ v ];
   s.var[ v ] = int( w );
   s.val[ v ].resize( std::size_t( t.range[ v ] ) );
   for( int d = 0 ; d < t.range[ v ] ; ++d )
    s.val[ v ][ std::size_t( d ) ] = int( a[ fact( int( v ) , d ) ] -
                                          first[ w ] );
   }
  gens.push_back( std::move( s ) );
  } );
 return( gens );
 }

/*--------------------------------------------------------------------------*/
/*----------------------- End File PlanningBliss.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
