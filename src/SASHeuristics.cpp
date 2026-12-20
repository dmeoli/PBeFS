/*--------------------------------------------------------------------------*/
/*------------------------- File SASHeuristics.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the heuristics of classical planning: the classes
 * RelaxedHeuristic, LMCut, SASPatternDatabase, SASMergeAndShrink,
 * SASCartesianAbstraction and SASAdditiveCartesian.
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

#include <chrono>

#include <cstdint>

#include <functional>

#include <limits>

#include <map>

#include <queue>

#include <span>

#include <stdexcept>

#include <utility>

#include "PBeFS/astar/CartesianAbstraction.h"

#include "PBeFS/astar/CostPartitioning.h"

#include "PBeFS/astar/SASHeuristics.h"

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

using namespace PBeFS_di_unipi_it;

namespace {

/// a min-queue of the pairs ( cost , fact )
using MinQueue = std::priority_queue< std::pair< int , int > ,
                                      std::vector< std::pair< int , int > > ,
                                      std::greater<> >;

/// empties q, keeping its storage
void clear( MinQueue & q )
{
 while( ! q.empty() )
  q.pop();
 }

/// a min-queue of the facts by an integer key, a bucket queue or a heap
class FactQueue {

 public:

 /// empties the queue, which becomes a bucket queue if buckets
 void reset( bool buckets ) {
  f_buckets = buckets;
  if( f_n > 0 )
   for( auto & b : v_bucket )
    b.clear();
  f_n = 0;
  clear( f_heap );
  }

 /// adds f with the key c >= 0
 void push( int c , int f ) {
  if( ! f_buckets ) {
   f_heap.emplace( c , f );
   return;
   }
  const auto k = std::size_t( c );
  if( k >= v_bucket.size() )
   v_bucket.resize( k + 1 );
  v_bucket[ k ].push_back( f );
  if( ( f_n == 0 ) || ( k < f_cur ) )
   f_cur = k;
  ++f_n;
  }

 /// takes a fact f of least key c, false if the queue is empty
 bool pop( int & c , int & f ) {
  if( ! f_buckets ) {
   if( f_heap.empty() )
    return( false );
   c = f_heap.top().first;
   f = f_heap.top().second;
   f_heap.pop();
   return( true );
   }
  if( f_n == 0 )
   return( false );
  while( v_bucket[ f_cur ].empty() )
   ++f_cur;
  c = int( f_cur );
  f = v_bucket[ f_cur ].back();
  v_bucket[ f_cur ].pop_back();
  --f_n;
  return( true );
  }

 private:

 bool f_buckets = false;                    ///< a bucket queue
 std::vector< std::vector< int > > v_bucket; ///< the facts by key
 std::size_t f_cur = 0;                     ///< no smaller key is used
 std::size_t f_n = 0;                       ///< the facts in the buckets
 MinQueue f_heap;                           ///< the heap

 };

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS RelaxedHeuristic -------------------------*/
/*--------------------------------------------------------------------------*/

RelaxedHeuristic::RelaxedHeuristic( const StripsTask & task , Kind kind )
 : f_task( task ) , f_kind( kind )
{
 std::vector< std::vector< int > > of( std::size_t( task.num_facts ) );
 for( std::size_t o = 0 ; o < task.ops.size() ; ++o ) {
  const auto & op = task.ops[ o ];
  for( int q : op.add ) {
   const int u = int( v_unary.size() );
   v_unary.push_back( { q , int( o ) , op.cost , int( op.pre.size() ) } );
   if( op.pre.empty() )
    v_free.push_back( u );
   for( int p : op.pre )
    of[ std::size_t( p ) ].push_back( u );
   }
  }
 v_first.push_back( 0 );
 for( const auto & l : of ) {
  v_of.insert( v_of.end() , l.begin() , l.end() );
  v_first.push_back( int( v_of.size() ) );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

int RelaxedHeuristic::operator()( const std::vector< int > & s ) const
{
 thread_local std::vector< int > cost , left , agg , best;
 thread_local std::vector< char > done;
 thread_local MinQueue q;
 const auto nf = std::size_t( f_task.num_facts );
 cost.assign( nf , dead_end );
 best.assign( nf , -1 );
 done.assign( nf , 0 );
 left.resize( v_unary.size() );
 agg.assign( v_unary.size() , 0 );
 for( std::size_t u = 0 ; u < v_unary.size() ; ++u )
  left[ u ] = v_unary[ u ].npre;
 clear( q );

 const auto relax = [ & ]( int f , int c , int u ) {
  if( c < cost[ std::size_t( f ) ] ) {
   cost[ std::size_t( f ) ] = c;
   best[ std::size_t( f ) ] = u;
   q.emplace( c , f );
   }
  };
 for( std::size_t v = 0 ; v < s.size() ; ++v )
  relax( f_task.fact( int( v ) , s[ v ] ) , 0 , -1 );
 for( int u : v_free )
  relax( v_unary[ std::size_t( u ) ].eff , v_unary[ std::size_t( u ) ].cost ,
         u );

 // the goal facts still to be settled
 std::size_t goals = 0;
 for( int g : f_task.goal )
  if( cost[ std::size_t( g ) ] != 0 )
   ++goals;
 const bool sum = f_kind != Kind::hmax;
 while( ( goals > 0 ) && ! q.empty() ) {
  const auto [ c , f ] = q.top();
  q.pop();
  if( done[ std::size_t( f ) ] )
   continue;
  done[ std::size_t( f ) ] = 1;
  if( std::binary_search( f_task.goal.begin() , f_task.goal.end() , f ) &&
      ( c > 0 ) )
   --goals;
  for( int k = v_first[ std::size_t( f ) ] ;
       k < v_first[ std::size_t( f ) + 1 ] ; ++k ) {
   const auto u = std::size_t( v_of[ std::size_t( k ) ] );
   agg[ u ] = sum ? agg[ u ] + c : std::max( agg[ u ] , c );
   if( --left[ u ] == 0 )
    relax( v_unary[ u ].eff , agg[ u ] + v_unary[ u ].cost , int( u ) );
   }
  }

 int h = 0;
 for( int g : f_task.goal ) {
  const int c = cost[ std::size_t( g ) ];
  if( c == dead_end )
   return( dead_end );
  h = f_kind == Kind::hmax ? std::max( h , c ) : h + c;
  }
 if( f_kind != Kind::hff )
  return( h );

 // the relaxed plan, from the goal back through the best supporters
 thread_local std::vector< char > used;
 thread_local std::vector< int > stack;
 used.assign( f_task.ops.size() , 0 );
 std::fill( done.begin() , done.end() , 0 );
 stack.assign( f_task.goal.begin() , f_task.goal.end() );
 h = 0;
 while( ! stack.empty() ) {
  const auto f = std::size_t( stack.back() );
  stack.pop_back();
  if( done[ f ] || ( best[ f ] < 0 ) )
   continue;
  done[ f ] = 1;
  const auto o = std::size_t( v_unary[ std::size_t( best[ f ] ) ].op );
  if( used[ o ] )
   continue;
  used[ o ] = 1;
  h += f_task.ops[ o ].cost;
  stack.insert( stack.end() , f_task.ops[ o ].pre.begin() ,
                f_task.ops[ o ].pre.end() );
  }
 return( h );
 }

/*--------------------------------------------------------------------------*/
/*------------------------------ CLASS LMCut -------------------------------*/
/*--------------------------------------------------------------------------*/

LMCut::LMCut( const StripsTask & task )
 : f_task( task ) , f_true( task.num_facts ) , f_goal( task.num_facts + 1 )
{
 const auto nf = std::size_t( task.num_facts ) + 2;
 const auto no = task.ops.size() + 1;
 v_pre_first.push_back( 0 );
 v_add_first.push_back( 0 );
 int max_cost = 0;
 const auto push = [ & ]( const std::vector< int > & pre ,
                          const std::vector< int > & add , int cost ) {
  if( pre.empty() )
   v_pre.push_back( f_true );
  else
   v_pre.insert( v_pre.end() , pre.begin() , pre.end() );
  v_add.insert( v_add.end() , add.begin() , add.end() );
  v_pre_first.push_back( int( v_pre.size() ) );
  v_add_first.push_back( int( v_add.size() ) );
  v_cost.push_back( cost );
  max_cost = std::max( max_cost , cost );
  };
 for( const auto & op : task.ops )
  push( op.pre , op.add , op.cost );
 push( task.goal , { f_goal } , 0 );

 // the transposed lists, by counting
 const auto transpose = [ & ]( const std::vector< int > & first ,
                               const std::vector< int > & list ,
                               std::vector< int > & tfirst ,
                               std::vector< int > & tlist ) {
  tfirst.assign( nf + 1 , 0 );
  for( int f : list )
   ++tfirst[ std::size_t( f ) + 1 ];
  for( std::size_t f = 0 ; f < nf ; ++f )
   tfirst[ f + 1 ] += tfirst[ f ];
  tlist.resize( list.size() );
  std::vector< int > at( tfirst.begin() , tfirst.end() - 1 );
  for( std::size_t o = 0 ; o < no ; ++o )
   for( int k = first[ o ] ; k < first[ o + 1 ] ; ++k )
    tlist[ std::size_t( at[ std::size_t( list[ std::size_t( k ) ] ) ]++ ) ] =
     int( o );
  };
 transpose( v_pre_first , v_pre , v_of_first , v_of );
 transpose( v_add_first , v_add , v_by_first , v_by );
 f_buckets = std::size_t( max_cost ) * nf <= ( std::size_t( 1 ) << 18 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

int LMCut::operator()( const std::vector< int > & s ) const
{
 constexpr std::uint8_t zone = 1;            // in the goal zone
 constexpr std::uint8_t seen = 2;            // reached before the zone
 thread_local std::vector< int > hm , cur , left , supp , stack , touched;
 thread_local std::vector< int > cut , chosen , listed , into;
 thread_local std::vector< std::uint8_t > mark;
 thread_local FactQueue q;
 const auto nf = std::size_t( f_task.num_facts ) + 2;
 const auto no = v_cost.size();
 hm.assign( nf , dead_end );
 mark.assign( nf , 0 );
 cur.assign( v_cost.begin() , v_cost.end() );
 supp.assign( no , -1 );
 chosen.assign( no , 0 );                    // the round of the choice
 listed.assign( no , 0 );                    // the round of the listing
 int rnd = 0;
 left.resize( no );
 for( std::size_t o = 0 ; o < no ; ++o )
  left[ o ] = v_pre_first[ o + 1 ] - v_pre_first[ o ];
 q.reset( f_buckets );

 const auto relax_adds = [ & ]( std::size_t o , int c ) {
  for( int k = v_add_first[ o ] ; k < v_add_first[ o + 1 ] ; ++k ) {
   const auto a = std::size_t( v_add[ std::size_t( k ) ] );
   if( c < hm[ a ] ) {
    hm[ a ] = c;
    q.push( c , int( a ) );
    }
   }
  };

 // the last precondition of o of largest h^max
 const auto last_largest = [ & ]( std::size_t o ) {
  int b = v_pre[ std::size_t( v_pre_first[ o ] ) ];
  for( int j = v_pre_first[ o ] + 1 ; j < v_pre_first[ o + 1 ] ; ++j ) {
   const int p = v_pre[ std::size_t( j ) ];
   if( hm[ std::size_t( p ) ] >= hm[ std::size_t( b ) ] )
    b = p;
   }
  return( b );
  };

 // the precondition of o in the justification graph, among those of
 // largest h^max: one in the goal zone, else one that no operator of cost
 // zero adds, else the last in the sorted order [see Lauer and Fickert,
 // HSDIP 2020]
 const auto choose = [ & ]( std::size_t o ) {
  const int hv = hm[ std::size_t( supp[ o ] ) ];
  int b = supp[ o ] , rank = -1;
  for( int j = v_pre_first[ o ] ; j < v_pre_first[ o + 1 ] ; ++j ) {
   const int p = v_pre[ std::size_t( j ) ];
   if( hm[ std::size_t( p ) ] != hv )
    continue;
   int r = 0;
   if( mark[ std::size_t( p ) ] == zone )
    r = 2;
   else {
    r = 1;
    for( int k = v_by_first[ std::size_t( p ) ] ;
         k < v_by_first[ std::size_t( p ) + 1 ] ; ++k ) {
     const auto a = std::size_t( v_by[ std::size_t( k ) ] );
     if( ( cur[ a ] == 0 ) && ( supp[ a ] >= 0 ) ) {
      r = 0;
      break;
      }
     }
    }
   if( r >= rank ) {
    rank = r;
    b = p;
    }
   }
  return( b );
  };

 // h^max, with the precondition chosen when the operator is reached
 for( std::size_t v = 0 ; v < s.size() ; ++v ) {
  const auto f = std::size_t( f_task.fact( int( v ) , s[ v ] ) );
  hm[ f ] = 0;
  q.push( 0 , int( f ) );
  }
 hm[ std::size_t( f_true ) ] = 0;
 q.push( 0 , f_true );
 int c , f;
 while( q.pop( c , f ) ) {
  if( c != hm[ std::size_t( f ) ] )
   continue;
  for( int k = v_of_first[ std::size_t( f ) ] ;
       k < v_of_first[ std::size_t( f ) + 1 ] ; ++k ) {
   const auto o = std::size_t( v_of[ std::size_t( k ) ] );
   if( --left[ o ] == 0 ) {
    supp[ o ] = last_largest( o );
    relax_adds( o , c + cur[ o ] );
    }
   }
  }
 if( hm[ std::size_t( f_goal ) ] == dead_end )
  return( dead_end );

 int h = 0;
 while( hm[ std::size_t( f_goal ) ] > 0 ) {
  // the goal zone: the facts reaching the goal through cost zero, the
  // precondition of an operator into it chosen when it is first needed
  ++rnd;
  into.clear();
  touched.assign( 1 , f_goal );
  mark[ std::size_t( f_goal ) ] = zone;
  stack.assign( 1 , f_goal );
  while( ! stack.empty() ) {
   const auto g = std::size_t( stack.back() );
   stack.pop_back();
   for( int k = v_by_first[ g ] ; k < v_by_first[ g + 1 ] ; ++k ) {
    const auto o = std::size_t( v_by[ std::size_t( k ) ] );
    if( supp[ o ] < 0 )
     continue;
    if( cur[ o ] > 0 ) {                     // chosen when the zone is known
     if( listed[ o ] != rnd ) {
      listed[ o ] = rnd;
      into.push_back( int( o ) );
      }
     continue;
     }
    if( chosen[ o ] != rnd ) {
     chosen[ o ] = rnd;
     supp[ o ] = choose( o );
     }
    const int p = supp[ o ];
    if( ! mark[ std::size_t( p ) ] ) {
     mark[ std::size_t( p ) ] = zone;
     touched.push_back( p );
     stack.push_back( p );
     }
    }
   }
  for( int o : into )
   if( chosen[ std::size_t( o ) ] != rnd ) {
    chosen[ std::size_t( o ) ] = rnd;
    supp[ std::size_t( o ) ] = choose( std::size_t( o ) );
    }

  // the cut: the operators into the zone from the facts reached before it
  stack.clear();
  for( std::size_t v = 0 ; v < s.size() ; ++v )
   stack.push_back( f_task.fact( int( v ) , s[ v ] ) );
  stack.push_back( f_true );
  for( int x : stack )
   mark[ std::size_t( x ) ] = seen;
  touched.insert( touched.end() , stack.begin() , stack.end() );
  cut.clear();
  int m = dead_end;
  while( ! stack.empty() ) {
   const int x = stack.back();
   stack.pop_back();
   for( int k = v_of_first[ std::size_t( x ) ] ;
        k < v_of_first[ std::size_t( x ) + 1 ] ; ++k ) {
    const auto o = std::size_t( v_of[ std::size_t( k ) ] );
    if( supp[ o ] != x )
     continue;
    bool into = false;
    for( int j = v_add_first[ o ] ; j < v_add_first[ o + 1 ] ; ++j ) {
     const auto a = std::size_t( v_add[ std::size_t( j ) ] );
     if( mark[ a ] == zone )
      into = true;
     else
      if( ! mark[ a ] ) {
       mark[ a ] = seen;
       touched.push_back( int( a ) );
       stack.push_back( int( a ) );
       }
     }
    if( into ) {
     cut.push_back( int( o ) );
     m = std::min( m , cur[ o ] );
     }
    }
   }
  if( ( m == dead_end ) || ( m <= 0 ) )
   throw( std::logic_error( "LMCut::operator(): an empty cut" ) );
  h += m;
  for( int x : touched )
   mark[ std::size_t( x ) ] = 0;

  // h^max again, from the effects of the cut, whose costs decrease
  for( int o : cut ) {
   cur[ std::size_t( o ) ] -= m;
   relax_adds( std::size_t( o ) , hm[ std::size_t( supp[ std::size_t( o ) ] ) ]
                                  + cur[ std::size_t( o ) ] );
   }
  while( q.pop( c , f ) ) {
   if( c != hm[ std::size_t( f ) ] )
    continue;
   for( int k = v_of_first[ std::size_t( f ) ] ;
        k < v_of_first[ std::size_t( f ) + 1 ] ; ++k ) {
    const auto o = std::size_t( v_of[ std::size_t( k ) ] );
    if( supp[ o ] != f )
     continue;
    supp[ o ] = last_largest( o );
    relax_adds( o , hm[ std::size_t( supp[ o ] ) ] + cur[ o ] );
    }
   }
  }
 return( h );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS SASPatternDatabase ------------------------*/
/*--------------------------------------------------------------------------*/

SASPatternDatabase::SASPatternDatabase( const SASTask & task ,
                                        std::vector< int > pattern )
 : v_pattern( std::move( pattern ) )
{
 std::sort( v_pattern.begin() , v_pattern.end() );
 v_pattern.erase( std::unique( v_pattern.begin() , v_pattern.end() ) ,
                  v_pattern.end() );
 const std::size_t n = task.num_vars();
 std::vector< int > where( n , -1 );     // the place of v in the pattern
 std::size_t size = 1;
 // at most 2^40 states, and no more than a std::size_t counts
 const std::size_t max_size = std::size_t( std::min< std::uint64_t >(
  std::uint64_t( 1 ) << 40 , std::numeric_limits< std::size_t >::max() ) );
 for( std::size_t k = 0 ; k < v_pattern.size() ; ++k ) {
  const int v = v_pattern[ k ];
  if( ( v < 0 ) || ( std::size_t( v ) >= n ) )
   throw( std::invalid_argument(
             "SASPatternDatabase::SASPatternDatabase: no such variable" ) );
  where[ std::size_t( v ) ] = int( k );
  v_mult.push_back( size );
  const auto r = std::size_t( task.range[ std::size_t( v ) ] );
  if( size > max_size / r )
   throw( std::invalid_argument(
             "SASPatternDatabase::SASPatternDatabase: too many states" ) );
  size *= r;
  }

 // the abstract operators, which change some variable of the pattern
 struct AOp {
  std::vector< std::pair< int , int > > pre;  ///< ( place , value )
  std::vector< std::pair< int , int > > eff;  ///< ( place , post )
  std::vector< int > any;                     ///< places with no value
  int cost;
  };
 std::vector< AOp > ops;
 for( std::size_t o = 0 ; o < task.ops.size() ; ++o ) {
  AOp a;
  a.cost = task.ops[ o ].cost;
  for( const auto & e : task.ops[ o ].effects ) {
   const int k = where[ std::size_t( e.var ) ];
   if( k < 0 )
    continue;
   a.eff.emplace_back( k , e.post );
   if( e.pre < 0 )
    a.any.push_back( k );
   }
  if( a.eff.empty() )
   continue;
  for( const auto & p : task.preconditions( o ) )
   if( where[ std::size_t( p.var ) ] >= 0 )
    a.pre.emplace_back( where[ std::size_t( p.var ) ] , p.val );
  ops.push_back( std::move( a ) );
  }

 const std::size_t np = v_pattern.size();
 const auto decode = [ & ]( std::size_t i , std::vector< int > & x ) {
  for( std::size_t k = 0 ; k < np ; ++k ) {
   const auto r = std::size_t( task.range[ std::size_t( v_pattern[ k ] ) ] );
   x[ k ] = int( i % r );
   i /= r;
   }
  };
 const auto encode = [ & ]( const std::vector< int > & x ) {
  std::size_t i = 0;
  for( std::size_t k = 0 ; k < np ; ++k )
   i += std::size_t( x[ k ] ) * v_mult[ k ];
  return( i );
  };

 // the goal states, then the Dijkstra search backward
 v_dist.assign( size , dead_end );
 MinQueue q;
 std::vector< int > x( np ) , y( np );
 for( std::size_t i = 0 ; i < size ; ++i ) {
  decode( i , x );
  bool goal = true;
  for( const auto & g : task.goal )
   if( ( where[ std::size_t( g.var ) ] >= 0 ) &&
       ( x[ std::size_t( where[ std::size_t( g.var ) ] ) ] != g.val ) )
    goal = false;
  if( goal ) {
   v_dist[ i ] = 0;
   q.emplace( 0 , int( i ) );
   }
  }
 while( ! q.empty() ) {
  const auto [ d , j ] = q.top();
  q.pop();
  if( d > v_dist[ std::size_t( j ) ] )
   continue;
  decode( std::size_t( j ) , x );
  for( const AOp & a : ops ) {
   bool ok = true;
   for( const auto & [ k , post ] : a.eff )
    ok = ok && ( x[ std::size_t( k ) ] == post );
   if( ! ok )
    continue;
   // the predecessor: the values asked before, the others as in j
   y = x;
   for( const auto & [ k , val ] : a.pre )
    y[ std::size_t( k ) ] = val;
   for( const auto & [ k , val ] : a.pre ) {    // a prevail must hold in j
    bool changed = false;
    for( const auto & e : a.eff )
     changed = changed || ( e.first == k );
    ok = ok && ( changed || ( x[ std::size_t( k ) ] == val ) );
    }
   if( ! ok )
    continue;
   // each variable of the effects with no value before takes any value
   const std::size_t base = encode( y );
   std::vector< int > any = a.any;
   const auto nd = d + a.cost;
   std::size_t total = 1;
   for( int k : any )
    total *= std::size_t( task.range[ std::size_t( v_pattern[
                                       std::size_t( k ) ] ) ] );
   for( std::size_t c = 0 ; c < total ; ++c ) {
    std::size_t i = base , r = c;
    for( int k : any ) {
     const auto rk = std::size_t( task.range[ std::size_t( v_pattern[
                                               std::size_t( k ) ] ) ] );
     i -= std::size_t( y[ std::size_t( k ) ] ) * v_mult[ std::size_t( k ) ];
     i += ( r % rk ) * v_mult[ std::size_t( k ) ];
     r /= rk;
     }
    if( nd < v_dist[ i ] ) {
     v_dist[ i ] = nd;
     q.emplace( nd , int( i ) );
     }
    }
   }
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

std::vector< int > SASPatternDatabase::greedy_pattern( const SASTask & task ,
                                                       std::size_t max_size )
{
 std::vector< char > in( task.num_vars() , 0 );
 std::vector< int > p;
 std::size_t size = 1;
 const auto fits = [ & ]( int v ) {
  return( ! in[ std::size_t( v ) ] &&
          ( size * std::size_t( task.range[ std::size_t( v ) ] ) <=
            max_size ) );
  };
 const auto add = [ & ]( int v ) {
  in[ std::size_t( v ) ] = 1;
  p.push_back( v );
  size *= std::size_t( task.range[ std::size_t( v ) ] );
  };
 for( const auto & g : task.goal )
  if( fits( g.var ) )
   add( g.var );
 for( bool grown = ! p.empty() ; grown ; ) {
  grown = false;
  std::vector< char > parent( task.num_vars() , 0 );
  for( std::size_t o = 0 ; o < task.ops.size() ; ++o ) {
   bool touches = false;
   for( const auto & e : task.ops[ o ].effects )
    touches = touches || in[ std::size_t( e.var ) ];
   if( ! touches )
    continue;
   for( const auto & f : task.preconditions( o ) )
    parent[ std::size_t( f.var ) ] = 1;
   }
  for( std::size_t v = 0 ; v < task.num_vars() ; ++v )
   if( parent[ v ] && fits( int( v ) ) ) {
    add( int( v ) );
    grown = true;
    break;
    }
  }
 return( p );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS SASMergeAndShrink -------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// a transition system [see LabelledTransitions], whose goal distances are
/// those of goal_distances() of CostPartitioning.h
using TransitionSystem = LabelledTransitions;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// x with its states renamed by m (-1 dropping a state) into nb states

TransitionSystem rename( const TransitionSystem & x ,
                         const std::vector< int > & m , int nb )
{
 TransitionSystem y;
 y.n = nb;
 y.init = x.init >= 0 ? m[ std::size_t( x.init ) ] : -1;
 y.goal.assign( std::size_t( nb ) , 0 );
 for( int s = 0 ; s < x.n ; ++s )
  if( ( m[ std::size_t( s ) ] >= 0 ) && x.goal[ std::size_t( s ) ] )
   y.goal[ std::size_t( m[ std::size_t( s ) ] ) ] = 1;
 y.irrelevant = x.irrelevant;
 y.tr.resize( x.tr.size() );
 for( std::size_t o = 0 ; o < x.tr.size() ; ++o ) {
  for( const auto & [ a , b ] : x.tr[ o ] )
   if( ( m[ std::size_t( a ) ] >= 0 ) && ( m[ std::size_t( b ) ] >= 0 ) )
    y.tr[ o ].emplace_back( m[ std::size_t( a ) ] , m[ std::size_t( b ) ] );
  std::sort( y.tr[ o ].begin() , y.tr[ o ].end() );
  y.tr[ o ].erase( std::unique( y.tr[ o ].begin() , y.tr[ o ].end() ) ,
                   y.tr[ o ].end() );
  }
 return( y );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the renaming that keeps the states of x reaching a goal and, if
/// reachable, only those reachable from its initial state; returns the
/// number of states kept

int prune_map( const TransitionSystem & x , const std::vector< int > & cost ,
               bool reachable , std::vector< int > & m )
{
 std::vector< char > seen( std::size_t( x.n ) , reachable ? 0 : 1 );
 if( reachable && ( x.init >= 0 ) ) {
  std::vector< std::vector< int > > succ( std::size_t( x.n ) );
  for( std::size_t o = 0 ; o < x.tr.size() ; ++o )
   if( ! x.irrelevant[ o ] )
    for( const auto & [ a , b ] : x.tr[ o ] )
     succ[ std::size_t( a ) ].push_back( b );
  std::vector< int > stack{ x.init };
  seen[ std::size_t( x.init ) ] = 1;
  while( ! stack.empty() ) {
   const int a = stack.back();
   stack.pop_back();
   for( int b : succ[ std::size_t( a ) ] )
    if( ! seen[ std::size_t( b ) ] ) {
     seen[ std::size_t( b ) ] = 1;
     stack.push_back( b );
     }
   }
  }
 const auto d = goal_distances( x , cost );
 m.assign( std::size_t( x.n ) , -1 );
 int k = 0;
 for( int s = 0 ; s < x.n ; ++s )
  if( seen[ std::size_t( s ) ] && ( d[ std::size_t( s ) ] != dead_end ) )
   m[ std::size_t( s ) ] = k++;
 return( k );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the greedy bisimulation of x with at most limit blocks, as a renaming;
/// every state of x reaches a goal; returns the number of blocks

int shrink_map( const TransitionSystem & x , const std::vector< int > & cost ,
                int limit , std::vector< int > & m )
{
 const auto h = goal_distances( x , cost );
 // the blocks of equal h, the largest values merged beyond the limit
 std::vector< int > values( h );
 std::sort( values.begin() , values.end() );
 values.erase( std::unique( values.begin() , values.end() ) ,
               values.end() );
 m.resize( std::size_t( x.n ) );
 for( int s = 0 ; s < x.n ; ++s )
  m[ std::size_t( s ) ] = std::min( int( std::lower_bound(
                                     values.begin() , values.end() ,
                                     h[ std::size_t( s ) ] ) -
                                    values.begin() ) , limit - 1 );
 int nb = std::min( int( values.size() ) , limit );
 if( int( values.size() ) >= limit )
  return( nb );

 // the transitions that keep h, by source
 std::vector< std::vector< std::pair< int , int > > > out(
                                                    std::size_t( x.n ) );
 for( std::size_t o = 0 ; o < x.tr.size() ; ++o )
  if( ! x.irrelevant[ o ] )
   for( const auto & [ a , b ] : x.tr[ o ] )
    if( h[ std::size_t( a ) ] == cost[ o ] + h[ std::size_t( b ) ] )
     out[ std::size_t( a ) ].emplace_back( int( o ) , b );

 for( ; ; ) {
  std::map< std::vector< int > , int > sig;
  std::vector< int > next( std::size_t( x.n ) );
  for( int s = 0 ; s < x.n ; ++s ) {
   std::vector< std::pair< int , int > > l;
   for( const auto & [ o , b ] : out[ std::size_t( s ) ] )
    l.emplace_back( o , m[ std::size_t( b ) ] );
   std::sort( l.begin() , l.end() );
   l.erase( std::unique( l.begin() , l.end() ) , l.end() );
   std::vector< int > key{ m[ std::size_t( s ) ] };
   for( const auto & [ o , b ] : l ) {
    key.push_back( o );
    key.push_back( b );
    }
   next[ std::size_t( s ) ] = sig.emplace( std::move( key ) ,
                                           int( sig.size() ) ).first->second;
   }
  const int k = int( sig.size() );
  if( ( k == nb ) || ( k > limit ) )
   return( nb );
  m = std::move( next );
  nb = k;
  }
 }

}  // end( anonymous namespace )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

SASMergeAndShrink::SASMergeAndShrink( const SASTask & task ,
                                      std::size_t max_states ,
                                      bool prune_unreachable )
{
 const std::size_t n = task.num_vars() , no = task.ops.size();
 const int bound = int( std::clamp< std::size_t >( max_states , 1 ,
                                                   std::size_t( 1 ) << 24 ) );
 std::vector< int > cost( no );
 std::vector< std::vector< SASTask::Fact > > pre( no );
 for( std::size_t o = 0 ; o < no ; ++o ) {
  cost[ o ] = task.ops[ o ].cost;
  pre[ o ] = task.preconditions( o );
  }

 // the causal graph: the parents of each variable
 std::vector< std::vector< char > > parent( n , std::vector< char >( n , 0 ) );
 for( std::size_t o = 0 ; o < no ; ++o )
  for( const auto & e : task.ops[ o ].effects ) {
   for( const auto & p : pre[ o ] )
    parent[ std::size_t( e.var ) ][ std::size_t( p.var ) ] = 1;
   for( const auto & f : task.ops[ o ].effects )
    parent[ std::size_t( e.var ) ][ std::size_t( f.var ) ] = 1;
   }
 // the ancestors of the goal, then the order of the linear merge
 std::vector< char > relevant( n , 0 ) , taken( n , 0 );
 std::vector< int > stack;
 for( const auto & g : task.goal )
  if( ! relevant[ std::size_t( g.var ) ] ) {
   relevant[ std::size_t( g.var ) ] = 1;
   stack.push_back( g.var );
   }
 while( ! stack.empty() ) {
  const auto v = std::size_t( stack.back() );
  stack.pop_back();
  for( std::size_t u = 0 ; u < n ; ++u )
   if( parent[ v ][ u ] && ! relevant[ u ] ) {
    relevant[ u ] = 1;
    stack.push_back( int( u ) );
    }
  }
 std::size_t next_goal = 0;
 for( ; ; ) {
  int pick = -1;
  for( std::size_t u = 0 ; ( u < n ) && ( pick < 0 ) ; ++u )
   if( relevant[ u ] && ! taken[ u ] )
    for( int v : v_vars )
     if( parent[ std::size_t( v ) ][ u ] ) {
      pick = int( u );
      break;
      }
  while( ( pick < 0 ) && ( next_goal < task.goal.size() ) ) {
   const int g = task.goal[ next_goal++ ].var;
   if( ! taken[ std::size_t( g ) ] )
    pick = g;
   }
  if( pick < 0 )
   break;
  taken[ std::size_t( pick ) ] = 1;
  v_vars.push_back( pick );
  v_range.push_back( task.range[ std::size_t( pick ) ] );
  }

 // the linear merge, the current system x
 TransitionSystem x;
 x.n = 1;
 x.goal.assign( 1 , 1 );
 x.tr.assign( no , {} );
 x.irrelevant.assign( no , 1 );
 for( std::size_t k = 0 ; k < v_vars.size() ; ++k ) {
  const int v = v_vars[ k ] , r = v_range[ k ];
  std::vector< int > m;
  // shrink x so that the product has at most bound states
  if( ( k > 0 ) && ( x.n > std::max( 1 , bound / r ) ) ) {
   const int nb = shrink_map( x , cost , std::max( 1 , bound / r ) , m );
   for( int & e : v_table.back() )
    if( e >= 0 )
     e = m[ std::size_t( e ) ];
   x = rename( x , m , nb );
   }
  // the atomic system of v
  TransitionSystem y;
  y.n = r;
  y.init = task.init[ std::size_t( v ) ];
  y.goal.assign( std::size_t( r ) , 1 );
  for( const auto & g : task.goal )
   if( g.var == v )
    for( int d = 0 ; d < r ; ++d )
     y.goal[ std::size_t( d ) ] = d == g.val;
  y.tr.assign( no , {} );
  y.irrelevant.assign( no , 1 );
  for( std::size_t o = 0 ; o < no ; ++o ) {
   for( const auto & e : task.ops[ o ].effects )
    if( e.var == v ) {
     y.irrelevant[ o ] = 0;
     for( int d = 0 ; d < r ; ++d )
      if( ( e.pre < 0 ) || ( e.pre == d ) )
       y.tr[ o ].emplace_back( d , e.post );
     }
   if( y.irrelevant[ o ] )
    for( const auto & p : task.ops[ o ].prevail )
     if( p.var == v ) {
      y.irrelevant[ o ] = 0;
      y.tr[ o ].emplace_back( p.val , p.val );
      }
   }
  // the synchronized product, the state ( a , d ) numbered a r + d
  TransitionSystem z;
  z.n = x.n * r;
  z.init = x.init * r + y.init;
  z.goal.resize( std::size_t( z.n ) );
  for( int a = 0 ; a < x.n ; ++a )
   for( int d = 0 ; d < r ; ++d )
    z.goal[ std::size_t( a * r + d ) ] = x.goal[ std::size_t( a ) ] &&
                                         y.goal[ std::size_t( d ) ];
  z.tr.assign( no , {} );
  z.irrelevant.assign( no , 0 );
  for( std::size_t o = 0 ; o < no ; ++o ) {
   if( x.irrelevant[ o ] && y.irrelevant[ o ] ) {
    z.irrelevant[ o ] = 1;
    continue;
    }
   std::vector< std::pair< int , int > > lx = x.tr[ o ] , ly = y.tr[ o ];
   if( x.irrelevant[ o ] )
    for( int a = 0 ; a < x.n ; ++a )
     lx.emplace_back( a , a );
   if( y.irrelevant[ o ] )
    for( int d = 0 ; d < r ; ++d )
     ly.emplace_back( d , d );
   for( const auto & [ a , b ] : lx )
    for( const auto & [ c , d ] : ly )
     z.tr[ o ].emplace_back( a * r + c , b * r + d );
   }
  // the table of the step, then the pruning
  std::vector< int > t( std::size_t( x.n ) * std::size_t( r ) );
  for( std::size_t i = 0 ; i < t.size() ; ++i )
   t[ i ] = int( i );
  const int kept = prune_map( z , cost , prune_unreachable , m );
  for( int & e : t )
   e = m[ std::size_t( e ) ];
  v_table.push_back( std::move( t ) );
  x = rename( z , m , kept );
  if( kept == 0 ) {                      // the initial state is a dead end
   v_vars.resize( v_table.size() );
   v_range.resize( v_table.size() );
   break;
   }
  }
 v_dist = x.n > 0 ? goal_distances( x , cost ) : std::vector< int >();
 if( v_vars.empty() )
  v_dist.assign( 1 , 0 );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- CLASS SASCartesianAbstraction ----------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// the SAS+ task as a FactoredDomain whose states are the vectors of the
/// values, the operators those of the task [see CartesianAbstraction.h]

class SASFactoredView {

 public:

 using state_type = std::vector< int >;
 using cost_type = int;

 explicit SASFactoredView( const SASTask & task ) : t( task ) {
  pre.resize( task.ops.size() );
  eff.resize( task.ops.size() );
  for( std::size_t o = 0 ; o < task.ops.size() ; ++o ) {
   for( const auto & f : task.preconditions( o ) )
    pre[ o ].push_back( { std::uint32_t( f.var ) , std::uint32_t( f.val ) } );
   for( const auto & e : task.ops[ o ].effects )
    eff[ o ].push_back( { std::uint32_t( e.var ) ,
                          std::uint32_t( e.post ) } );
   }
  }

 [[nodiscard]] std::size_t num_variables( void ) const {
  return( t.num_vars() );
  }

 [[nodiscard]] std::size_t range( std::uint32_t v ) const {
  return( std::size_t( t.range[ v ] ) );
  }

 [[nodiscard]] state_type initial_state( void ) const { return( t.init ); }

 [[nodiscard]] std::uint32_t value( const state_type & s ,
                                    std::uint32_t v ) const {
  return( std::uint32_t( s[ v ] ) );
  }

 [[nodiscard]] std::size_t num_operators( void ) const {
  return( t.ops.size() );
  }

 [[nodiscard]] cost_type operator_cost( std::uint32_t o ) const {
  return( t.ops[ o ].cost );
  }

 [[nodiscard]] std::span< const FactoredFact > preconditions(
  std::uint32_t o ) const { return( pre[ o ] ); }

 [[nodiscard]] std::span< const FactoredFact > effects( std::uint32_t o )
  const { return( eff[ o ] ); }

 template< class F >
 void for_each_precondition( std::uint32_t o , F && f ) const {
  for( const auto & x : pre[ o ] )
   f( x.var , x.value );
  }

 template< class F >
 void for_each_effect( std::uint32_t o , F && f ) const {
  for( const auto & x : eff[ o ] )
   f( x.var , x.value );
  }

 template< class F >
 void for_each_goal_fact( F && f ) const {
  for( const auto & g : t.goal )
   f( std::uint32_t( g.var ) , std::uint32_t( g.val ) );
  }

 private:

 const SASTask & t;                                   ///< the task
 std::vector< std::vector< FactoredFact > > pre;      ///< by operator
 std::vector< std::vector< FactoredFact > > eff;      ///< by operator

 };  // end( class( SASFactoredView ) )

static_assert( ContiguousFactoredDomain< SASFactoredView > );

/// the limits of the generic refinement, with no transition kept
CartesianLimits generic_limits( const SASCartesianAbstraction::Limits & l )
{
 CartesianLimits c;
 c.max_states = l.max_states;
 c.max_transitions = l.max_transitions;
 c.max_time = l.max_time;
 c.keep_transitions = false;
 return( c );
 }

/// the goal of the facts of goal, checked against the task
CartesianGoal sas_goal( const SASTask & task ,
                        std::span< const SASTask::Fact > goal )
{
 CartesianGoal g = CartesianGoal::any( task.num_vars() );
 for( const auto & f : goal ) {
  if( ( f.var < 0 ) || ( std::size_t( f.var ) >= task.num_vars() ) ||
      ( f.val < 0 ) || ( f.val >= task.range[ std::size_t( f.var ) ] ) )
   throw( std::invalid_argument(
           "SASCartesianAbstraction::build: a goal fact out of range" ) );
  g.values[ std::size_t( f.var ) ].assign( 1 , std::uint32_t( f.val ) );
  }
 return( g );
 }

}  // end( anonymous namespace )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

SASCartesianAbstraction::SASCartesianAbstraction( const SASTask & task ,
                                                  const Limits & limits )
{
 std::vector< int > cost( task.ops.size() );
 for( std::size_t o = 0 ; o < cost.size() ; ++o )
  cost[ o ] = task.ops[ o ].cost;
 build( task , task.goal , cost , limits );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

SASCartesianAbstraction::SASCartesianAbstraction( const SASTask & task ,
                                std::span< const SASTask::Fact > goal ,
                                std::span< const int > cost ,
                                const Limits & limits )
{
 build( task , goal , cost , limits );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the generic abstraction, whose distances and saturated costs fit an int
// since the costs do

template< class A >
void SASCartesianAbstraction::assign( const A & a )
{
 v_dist.resize( a.size() );
 for( std::size_t i = 0 ; i < v_dist.size() ; ++i )
  v_dist[ i ] = a.distances()[ i ] >= cp_infinity ? dead_end
                : int( a.distances()[ i ] );
 v_saturated.resize( a.saturated_costs().size() );
 for( std::size_t o = 0 ; o < v_saturated.size() ; ++o )
  v_saturated[ o ] = int( a.saturated_costs()[ o ] );
 f_transitions = a.num_transitions();
 f_exact = a.exact_init();
 const CartesianHierarchy & h = *a.hierarchy();
 v_split = h.split;
 v_node.resize( h.node.size() );
 for( std::size_t k = 0 ; k < v_node.size() ; ++k )
  v_node[ k ] = { h.node[ k ].var , h.node[ k ].first , h.node[ k ].left ,
                  h.node[ k ].right };
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void SASCartesianAbstraction::build( const SASTask & task ,
                                     std::span< const SASTask::Fact > goal ,
                                     std::span< const int > cost ,
                                     const Limits & limits )
{
 if( cost.size() != task.ops.size() )
  throw( std::invalid_argument(
          "SASCartesianAbstraction::build: one cost per operator" ) );
 const CartesianGoal g = sas_goal( task , goal );
 const SASFactoredView view( task );
 const std::vector< std::int64_t > c( cost.begin() , cost.end() );
 assign( CartesianAbstraction< SASFactoredView >(
          view , g , std::span< const std::int64_t >( c ) ,
          generic_limits( limits ) ) );
 }

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS SASAdditiveCartesian -----------------------*/
/*--------------------------------------------------------------------------*/

SASAdditiveCartesian::SASAdditiveCartesian( const SASTask & task ,
                            const SASCartesianAbstraction::Limits & limits )
{
 const SASFactoredView view( task );
 std::vector< std::int64_t > cost( task.ops.size() );
 for( std::size_t o = 0 ; o < cost.size() ; ++o )
  cost[ o ] = task.ops[ o ].cost;
 const std::vector< CartesianGoal > goals = goal_fact_goals( view );
 const auto a = additive_cartesian( view ,
                                    std::span< const CartesianGoal >( goals ) ,
                                    std::span< const std::int64_t >( cost ) ,
                                    generic_limits( limits ) );
 v_abs.reserve( a.size() );
 for( const auto & x : a ) {
  SASCartesianAbstraction y;
  y.assign( x );
  v_abs.push_back( std::move( y ) );
  }
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File SASHeuristics.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
